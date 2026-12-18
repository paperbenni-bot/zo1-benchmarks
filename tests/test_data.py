"""Small unit tests for data helpers."""

from __future__ import annotations

import numpy as np
import pytest

from benchmarks.zo1bench.data import upper_gene_symbols


def test_upper_gene_symbols() -> None:
    assert upper_gene_symbols(["tp53", "Brca1"]) == ["TP53", "BRCA1"]
    with pytest.raises(ValueError):
        upper_gene_symbols(["TP53", "tp53"])


def test_numpy_sanity() -> None:
    assert np.asarray([1.0, 2.0]).mean() == pytest.approx(1.5)
