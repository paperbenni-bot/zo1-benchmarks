"""Frozen split loading, hash verification, and GEARS split reproduction."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

import numpy as np


def canonical_split_hash(split: dict[str, Any]) -> str:
    payload = {k: split[k] for k in ("train", "val", "test")}
    raw = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(raw).hexdigest()


def load_split(path: Path) -> dict[str, Any]:
    with path.open(encoding="utf-8") as handle:
        data = json.load(handle)
    if not isinstance(data, dict):
        raise TypeError("split manifest must be a JSON object")
    return data


def verify_split_manifest(split: dict[str, Any]) -> None:
    expected = split.get("split_sha256")
    actual = canonical_split_hash(split)
    if expected != actual:
        raise ValueError(f"split hash mismatch: manifest {expected} vs canonical {actual}")
    train, val, test = (set(split[k]) for k in ("train", "val", "test"))
    if train & test or val & test or train & val:
        raise ValueError("train/val/test perturbations overlap")


def gears_simulation_split(
    allowed_genes: list[str],
    seed: int = 1,
    train_gene_set_size: float = 0.8,
    val_gene_set_size: float = 0.9,
) -> dict[str, list[str]]:
    """Replicate GEARS PertData.prepare_split('simulation', train_gene_set_size=.8)."""
    genes = np.unique(np.asarray(allowed_genes, dtype=str))
    if len(genes) == 0:
        raise ValueError("no allowed target genes")
    np.random.seed(seed)
    train_candidates = np.random.choice(
        genes, int(len(genes) * train_gene_set_size), replace=False
    )
    test_genes = sorted(str(x) for x in np.setdiff1d(genes, train_candidates).tolist())
    train_arr = np.unique(np.asarray(sorted(str(x) for x in train_candidates.tolist()), dtype=str))
    np.random.seed(seed)
    val_candidates = np.random.choice(
        train_arr, int(len(train_arr) * val_gene_set_size), replace=False
    )
    val_genes = sorted(str(x) for x in np.setdiff1d(train_arr, val_candidates).tolist())
    train_genes = sorted(str(x) for x in val_candidates.tolist())
    return {"train": train_genes, "val": val_genes, "test": test_genes}
