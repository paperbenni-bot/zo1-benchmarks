"""Tests for STRING kernel construction."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from benchmarks.zo1bench import kernel as kernel_mod


def test_combined_weight_modes() -> None:
    e = np.asarray([700.0, 1000.0, 0.0])
    d = np.asarray([0.0, 0.0, 900.0])
    prob = kernel_mod.combined_weight(e, d, "prob")
    assert prob[0] == pytest.approx(0.7)
    assert prob[1] == pytest.approx(1.0)
    assert prob[2] == pytest.approx(0.9)
    assert kernel_mod.combined_weight(e, d, "max").tolist() == pytest.approx([0.7, 1.0, 0.9])
    assert kernel_mod.combined_weight(e, d, "mean").tolist() == pytest.approx([0.35, 0.5, 0.45])
    with pytest.raises(ValueError):
        kernel_mod.combined_weight(e, d, "bogus")


def test_build_kernel_topk_and_threshold(monkeypatch: pytest.MonkeyPatch) -> None:
    edges = pd.DataFrame(
        {
            "s1": ["A", "A", "A", "B", "B"],
            "s2": ["B", "C", "D", "C", "D"],
            "experimental": [900, 800, 750, 950, 100],
            "database": [0, 0, 0, 0, 500],
        }
    )
    monkeypatch.setattr(kernel_mod, "load_filtered_edges", lambda genes, string_dir=None: edges)
    kernel = kernel_mod.build_string_kernel(
        ["A", "B", "C", "D"],
        ["A", "B", "C"],
        top_k=2,
        confidence=0.7,
        combine="prob",
    )
    row_a = kernel.row("A")
    assert row_a[0] == 0.0
    assert row_a[1] == pytest.approx(0.9)
    assert row_a[2] == pytest.approx(0.8)
    assert row_a[3] == pytest.approx(0.0)  # truncated after top-2 neighbours
    row_b = kernel.row("B")
    assert row_b[2] == pytest.approx(0.95)
    assert row_b[3] == 0.0  # below confidence threshold
    with pytest.raises(KeyError):
        kernel.row("MISSING")
