"""Tests for the adapted scPerturBench metrics and determinism helpers."""

from __future__ import annotations

import numpy as np
import pytest

from benchmarks.zo1bench.evaluate import (
    deterministic_rng_seed,
    synthetic_cells_from_mean,
)
from benchmarks.zo1bench.metrics import (
    deg_overlap,
    energy_distance,
    mean_squared_distance,
    pearson_delta,
    pearson_distance,
    symmetric_kl,
    wasserstein_sinkhorn,
    welch_t_scores,
)


def test_metrics_known_identities() -> None:
    x = np.asarray([[0.0, 1.0], [2.0, 3.0]])
    y = x.copy()
    assert mean_squared_distance(x, y) == pytest.approx(0.0)
    assert pearson_delta(x, y, np.zeros(2)) == pytest.approx(1.0)
    assert pearson_distance(x, y, np.zeros(2)) == pytest.approx(0.0)
    assert symmetric_kl(x, y) == pytest.approx(0.0, abs=1e-9)
    assert energy_distance(x, y) == pytest.approx(0.0, abs=1e-9)
    assert wasserstein_sinkhorn(x, y) == pytest.approx(0.0, abs=1e-8)
    y_shift = x + 1.0
    assert mean_squared_distance(x, y_shift) == pytest.approx(1.0)


def test_pearson_delta_constant_returns_zero() -> None:
    x = np.ones((4, 5))
    y = np.arange(10, dtype=float).reshape(2, 5)
    assert pearson_delta(x, y, np.zeros(5)) == 0.0


def test_welch_t_and_deg_overlap() -> None:
    rng = np.random.default_rng(0)
    ctrl = rng.normal(size=(20, 6))
    group = ctrl.copy()
    group[:, 2] += 5.0
    scores = np.abs(welch_t_scores(group, ctrl))
    assert int(np.argmax(scores)) == 2
    delta = np.zeros(6)
    delta[2] = 1.0
    delta[4] = 0.1
    overlap = deg_overlap([2, 3], delta, 2)
    assert overlap["overlap_fraction"] == pytest.approx(0.5)
    assert overlap["jaccard"] == pytest.approx(1.0 / 3.0)


def test_deterministic_seed_and_synthetic_cells() -> None:
    seed_a = deterministic_rng_seed("zo1_reimpl", "ASCC3")
    seed_b = deterministic_rng_seed("zo1_reimpl", "ASCC3")
    seed_c = deterministic_rng_seed("zo1_reimpl", "CHERP")
    assert seed_a == seed_b != seed_c
    mean = np.asarray([1.0, 2.0, 3.0])
    std = np.asarray([0.5, 0.5, 0.5])
    a = synthetic_cells_from_mean(mean, 100, std, seed_a)
    b = synthetic_cells_from_mean(mean, 100, std, seed_a)
    assert a.shape == (100, 3)
    assert np.array_equal(a, b)
    assert np.allclose(a.mean(axis=0), mean, atol=0.2)
