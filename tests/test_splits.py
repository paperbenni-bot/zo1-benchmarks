"""Tests for frozen split loading, hashing, and GEARS split reproduction."""

from __future__ import annotations

import json

import pytest

from benchmarks.zo1bench.splits import (
    canonical_split_hash,
    gears_simulation_split,
    load_split,
    verify_split_manifest,
)


def test_gears_split_partition_and_determinism() -> None:
    genes = [f"G{i:03d}" for i in range(73)]
    split = gears_simulation_split(genes, seed=1)
    assert len(split["train"]) == 52
    assert len(split["val"]) == 6
    assert len(split["test"]) == 15
    all_genes = split["train"] + split["val"] + split["test"]
    assert len(all_genes) == len(set(all_genes)) == 73
    assert split == gears_simulation_split(genes, seed=1)
    assert canonical_split_hash(split) == canonical_split_hash(split)


def test_frozen_split_manifests_verify_and_test_sets_match_gears() -> None:
    from benchmarks.zo1bench.config import get_dataset_spec

    expected_test = {
        "adamson": [
            "ASCC3",
            "CHERP",
            "COPB1",
            "DDOST",
            "DERL2",
            "DHDDS",
            "EIF2B3",
            "EIF2S1",
            "FARSB",
            "HSD17B12",
            "P4HB",
            "SEL1L",
            "TIMM44",
            "TMED2",
            "YIPF5",
        ],
        "papalexi": ["IFNGR1", "IRF7", "JAK2", "MYC", "NFKBIA"],
    }
    for key in ("adamson", "papalexi", "frangieh"):
        spec = get_dataset_spec(key)
        split = load_split(spec.split_path)
        verify_split_manifest(split)
        assert set(split["train"]).isdisjoint(split["test"])
        assert set(split["val"]).isdisjoint(split["test"])
        if key in expected_test:
            assert split["test"] == expected_test[key]
        allowed = sorted(split["train"] + split["val"] + split["test"])
        reproduced = gears_simulation_split(allowed, seed=1)
        assert reproduced["test"] == split["test"]
        assert reproduced["train"] == split["train"]
        assert reproduced["val"] == split["val"]


def test_verify_split_manifest_rejects_tampering() -> None:
    manifest = {
        "train": ["A"],
        "val": ["B"],
        "test": ["C"],
        "split_sha256": canonical_split_hash({"train": ["A"], "val": ["B"], "test": ["C"]}),
    }
    verify_split_manifest(manifest)
    bad = dict(manifest)
    bad["test"] = ["D"]
    with pytest.raises(ValueError):
        verify_split_manifest(bad)


def test_load_split_reads_json(tmp_path) -> None:
    path = tmp_path / "split.json"
    payload = {"train": ["A"], "val": ["B"], "test": ["C"], "split_sha256": "x"}
    path.write_text(json.dumps(payload), encoding="utf-8")
    assert load_split(path) == payload
