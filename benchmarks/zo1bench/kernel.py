"""STRING v12 experimental/database kernel for Zo-1 unseen-gene retrieval."""

from __future__ import annotations

import hashlib
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from .config import (
    STRING_DIR,
    STRING_INFO_URL,
    STRING_LINKS_URL,
    ZO1_KERNEL_COMBINE,
    ZO1_STRING_CHANNELS,
    ZO1_STRING_CONFIDENCE,
    ZO1_STRING_TOP_K,
)
from .data import download_file


def ensure_string_files(string_dir: Path | None = None) -> tuple[Path, Path]:
    base = string_dir or STRING_DIR
    info = download_file(STRING_INFO_URL, base / "9606.protein.info.v12.0.txt.gz")
    links = download_file(
        STRING_LINKS_URL, base / "9606.protein.links.detailed.v12.0.txt.gz"
    )
    return info, links


def _edge_cache_path(string_dir: Path, symbols: set[str]) -> Path:
    digest = hashlib.sha256(",".join(sorted(symbols)).encode()).hexdigest()[:16]
    return string_dir / f"filtered_edges_{digest}.pkl"


def load_filtered_edges(
    gene_symbols: list[str],
    string_dir: Path | None = None,
) -> pd.DataFrame:
    """Load STRING links restricted to protein pairs whose symbols are in the panel."""
    base = string_dir or STRING_DIR
    info_path, links_path = ensure_string_files(base)
    symbols = {g.upper() for g in gene_symbols}
    cache_path = _edge_cache_path(base, symbols)
    if cache_path.exists():
        cached = pd.read_pickle(cache_path)
        if isinstance(cached, pd.DataFrame):
            return cached
        raise TypeError(f"invalid STRING edge cache: {cache_path}")

    info = pd.read_csv(info_path, sep="\t")
    info.columns = ["string_protein_id", "preferred_name", "protein_size", "annotation"]
    info["symbol"] = info["preferred_name"].astype(str).str.upper()
    protein_to_symbol = dict(
        zip(info["string_protein_id"].astype(str), info["symbol"], strict=True)
    )
    frames: list[pd.DataFrame] = []
    usecols = ["protein1", "protein2", "experimental", "database"]
    for chunk in pd.read_csv(
        links_path,
        sep=" ",
        usecols=usecols,
        chunksize=2_000_000,
        dtype={
            "protein1": "string",
            "protein2": "string",
            "experimental": "int32",
            "database": "int32",
        },
    ):
        chunk["s1"] = chunk["protein1"].map(protein_to_symbol)
        chunk["s2"] = chunk["protein2"].map(protein_to_symbol)
        mask = chunk["s1"].isin(symbols) & chunk["s2"].isin(symbols)
        if mask.any():
            frames.append(
                chunk.loc[mask, ["s1", "s2", "experimental", "database"]].reset_index(drop=True)
            )
    if not frames:
        edges = pd.DataFrame(
            columns=["s1", "s2", "experimental", "database"]
        )
    else:
        edges = pd.concat(frames, ignore_index=True)
    edges.to_pickle(cache_path)
    return edges


def combined_weight(
    experimental: np.ndarray,
    database: np.ndarray,
    combine: str = ZO1_KERNEL_COMBINE,
) -> np.ndarray:
    """Return the STRING edge confidence restricted to experimental+database channels."""
    e = np.asarray(experimental, dtype=np.float64) / 1000.0
    d = np.asarray(database, dtype=np.float64) / 1000.0
    if combine == "prob":
        return 1.0 - (1.0 - e) * (1.0 - d)
    if combine == "max":
        return np.maximum(e, d)
    if combine == "sum_clipped":
        return np.minimum(e + d, 1.0)
    if combine == "mean":
        return 0.5 * (e + d)
    raise ValueError(f"unknown STRING combine mode: {combine!r}")


@dataclass
class StringKernel:
    """Dense kernel rows for requested perturbations against the full gene panel."""

    gene_symbols: list[str]
    rows: dict[str, np.ndarray]

    def __post_init__(self) -> None:
        self._index = {g: i for i, g in enumerate(self.gene_symbols)}

    def row(self, perturbation: str) -> np.ndarray:
        gene = perturbation.upper()
        if gene not in self.rows:
            raise KeyError(f"no kernel row for perturbation {perturbation!r}")
        return self.rows[gene]


def build_string_kernel(
    gene_symbols: list[str],
    query_genes: list[str],
    *,
    string_dir: Path | None = None,
    top_k: int = ZO1_STRING_TOP_K,
    confidence: float = ZO1_STRING_CONFIDENCE,
    channels: tuple[str, str] = ZO1_STRING_CHANNELS,
    combine: str = ZO1_KERNEL_COMBINE,
) -> StringKernel:
    """Build row-truncated STRING kernel rows for requested query genes.

    Matches arXiv:2612.04139v2 §4.2.1: STRING v12 edge weights restricted to the
    experimental and database channels at confidence >= 0.7, truncated to the top
    m=32 neighbours per gene. The default `prob` combination is STRING's standard
    independent-evidence combination applied to the two retained channels.
    """
    if channels != ("experimental", "database"):
        raise ValueError("only the experimental+database channels are supported")
    genes = [g.upper() for g in gene_symbols]
    gene_to_index = {g: i for i, g in enumerate(genes)}
    queries = [g.upper() for g in query_genes]
    missing_queries = [g for g in queries if g not in gene_to_index]
    if missing_queries:
        raise KeyError(f"query genes missing from panel: {missing_queries[:5]}")

    edges = load_filtered_edges(genes, string_dir)
    e = combined_weight(edges["experimental"].to_numpy(), edges["database"].to_numpy(), combine)
    keep = e >= confidence
    s1 = edges["s1"].to_numpy()[keep]
    s2 = edges["s2"].to_numpy()[keep]
    weights = e[keep]
    if s1.size:
        # Keep both directed orientations, deduplicate unordered pairs, then top-k per source.
        directed = pd.DataFrame({"i": s1, "j": s2, "w": weights})
        reverse = directed.rename(columns={"i": "j", "j": "i"})
        both = pd.concat([directed, reverse], ignore_index=True)
        both = both.groupby(["i", "j"], as_index=False)["w"].max()
        both = both.sort_values(["i", "w"], ascending=[True, False])
        both = both.groupby("i", sort=False).head(top_k)
    else:
        both = pd.DataFrame(columns=["i", "j", "w"])

    row_map: dict[str, np.ndarray] = {}
    by_source: dict[str, pd.DataFrame] = {
        str(k): group for k, group in both.groupby("i", sort=False)
    }
    n_genes = len(genes)
    for query in queries:
        vec = np.zeros(n_genes, dtype=np.float32)
        frame = by_source.get(query)
        if frame is not None:
            idx = np.asarray([gene_to_index[str(g)] for g in frame["j"]], dtype=np.int64)
            vec[idx] = frame["w"].to_numpy(dtype=np.float32)
        vec[gene_to_index[query]] = 0.0
        row_map[query] = vec
    return StringKernel(gene_symbols=genes, rows=row_map)
