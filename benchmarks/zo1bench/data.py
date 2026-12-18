"""Streaming AnnData summaries and scPerturBench data acquisition helpers."""

from __future__ import annotations

import gzip
import hashlib
import shutil
import urllib.request
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np

from .config import (
    GEARS_CACHE_DIR,
    GEARS_ESSENTIAL_PERT_GENES_URL,
    GEARS_GENE2GO_URL,
    DatasetSpec,
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def download_file(url: str, dest: Path, timeout: int = 180) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    tmp = dest.with_name(dest.name + ".tmp")
    with urllib.request.urlopen(url, timeout=timeout) as response, tmp.open("wb") as out:
        shutil.copyfileobj(response, out)
    tmp.replace(dest)
    return dest


def ensure_dataset_h5ad(spec: DatasetSpec) -> Path:
    h5ad_path = spec.h5ad_path
    if h5ad_path.exists() and h5ad_path.stat().st_size > 0:
        return h5ad_path
    if spec.gz_url is None:
        raise FileNotFoundError(f"missing dataset h5ad: {h5ad_path}")
    gz_path = h5ad_path.with_name(h5ad_path.name + ".gz")
    download_file(spec.gz_url, gz_path)
    h5ad_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = h5ad_path.with_name(h5ad_path.name + ".tmp")
    with gzip.open(gz_path, "rb") as src, tmp.open("wb") as dst:
        shutil.copyfileobj(src, dst)
    tmp.replace(h5ad_path)
    return h5ad_path


def ensure_gears_cache(cache_dir: Path | None = None) -> tuple[Path, Path]:
    base = cache_dir or GEARS_CACHE_DIR
    gene2go = download_file(GEARS_GENE2GO_URL, base / "gene2go_all.pkl")
    essential = download_file(GEARS_ESSENTIAL_PERT_GENES_URL, base / "essential_all_data_pert_genes.pkl")
    return gene2go, essential


def upper_gene_symbols(var_names: Any) -> list[str]:
    symbols = [str(v).upper() for v in var_names]
    if len(set(symbols)) != len(symbols):
        raise ValueError("uppercased gene symbols are not unique")
    return symbols


@dataclass
class DatasetSummary:
    """Sufficient statistics for condition pseudobulks without loading all layers."""

    path: Path
    n_obs: int
    gene_symbols: list[str]
    labels: np.ndarray
    condition_counts: dict[str, int]
    condition_means: dict[str, np.ndarray]
    condition_stds: dict[str, np.ndarray]

    @property
    def n_genes(self) -> int:
        return len(self.gene_symbols)

    @property
    def gene_to_index(self) -> dict[str, int]:
        return {g: i for i, g in enumerate(self.gene_symbols)}

    @property
    def control_mean(self) -> np.ndarray:
        return self.condition_means["control"]


def summarize_dataset(path: Path, chunk_size: int = 4096) -> DatasetSummary:
    adata = ad.read_h5ad(path, backed="r")
    try:
        if not isinstance(adata, ad.AnnData):
            raise TypeError("expected AnnData")
        if "perturbation" not in adata.obs:
            raise KeyError("adata.obs is missing 'perturbation'")
        labels = adata.obs["perturbation"].astype(str).to_numpy()
        genes = upper_gene_symbols(adata.var_names)
        x = adata.X
        if x is None:
            raise ValueError("adata.X is missing")
        n_obs, n_vars = int(adata.n_obs), int(adata.n_vars)
        if n_vars != len(genes):
            raise ValueError("var_names length mismatch")
        conditions = sorted(str(c) for c in np.unique(labels))
        counts = {c: 0 for c in conditions}
        sums = {c: np.zeros(n_vars, dtype=np.float64) for c in conditions}
        sums2 = {c: np.zeros(n_vars, dtype=np.float64) for c in conditions}
        label_codes = {c: i for i, c in enumerate(conditions)}
        codes = np.asarray([label_codes[str(v)] for v in labels], dtype=np.int32)
        for start in range(0, n_obs, chunk_size):
            end = min(start + chunk_size, n_obs)
            block = np.asarray(x[start:end], dtype=np.float64)
            block_codes = codes[start:end]
            for code, condition in enumerate(conditions):
                mask = block_codes == code
                if not mask.any():
                    continue
                sub = block[mask]
                counts[condition] += int(sub.shape[0])
                sums[condition] += sub.sum(axis=0)
                sums2[condition] += np.square(sub).sum(axis=0)
    finally:
        adata.file.close()
    means: dict[str, np.ndarray] = {}
    stds: dict[str, np.ndarray] = {}
    for condition in conditions:
        n = counts[condition]
        if n <= 0:
            raise ValueError(f"empty condition {condition!r}")
        mean = sums[condition] / n
        var = np.maximum(sums2[condition] / n - np.square(mean), 0.0)
        means[condition] = mean
        stds[condition] = np.sqrt(var)
    return DatasetSummary(
        path=path,
        n_obs=n_obs,
        gene_symbols=genes,
        labels=labels,
        condition_counts=counts,
        condition_means=means,
        condition_stds=stds,
    )


def load_selected_cells(
    path: Path,
    conditions: list[str] | set[str],
    chunk_size: int = 4096,
) -> tuple[np.ndarray, np.ndarray, list[str]]:
    """Load X only for rows matching selected perturbation labels."""
    adata = ad.read_h5ad(path, backed="r")
    try:
        labels = adata.obs["perturbation"].astype(str).to_numpy()
        genes = upper_gene_symbols(adata.var_names)
        selected = np.asarray(sorted(str(c) for c in conditions), dtype=object)
        selected_set = set(selected.tolist())
        keep = np.asarray([bool(str(v) in selected_set) for v in labels], dtype=bool)
        x = adata.X
        if x is None:
            raise ValueError("adata.X is missing")
        out_rows: list[np.ndarray] = []
        out_labels: list[str] = []
        for start in range(0, int(adata.n_obs), chunk_size):
            end = min(start + chunk_size, int(adata.n_obs))
            local = keep[start:end]
            if not local.any():
                continue
            block = np.asarray(x[start:end], dtype=np.float32)
            out_rows.append(block[local])
            out_labels.extend(labels[start:end][local].tolist())
        if not out_rows:
            raise ValueError("no cells matched selected conditions")
        x_out = np.concatenate(out_rows, axis=0).astype(np.float32)
        labels_out = np.asarray(out_labels, dtype=object)
    finally:
        adata.file.close()
    return x_out, labels_out, genes
