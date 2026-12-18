"""Tests for the Zo-1 closed-form mean head."""

from __future__ import annotations

import numpy as np
import pytest

from benchmarks.zo1bench.kernel import StringKernel
from benchmarks.zo1bench.method import Zo1Config, fit_zo1, model_summary


def make_toy_problem() -> tuple[
    list[str], list[str], dict[str, np.ndarray], np.ndarray, StringKernel
]:
    genes = ["G0", "G1", "G2", "G3", "G4"]
    train = ["G0", "G1", "G2"]
    ctrl = np.asarray([2.0, 2.0, 2.0, 2.0, 2.0])
    means: dict[str, np.ndarray] = {"control": ctrl}
    rng = np.random.default_rng(0)
    for pert in train:
        delta = rng.normal(scale=0.1, size=len(genes))
        delta[genes.index(pert)] = -0.5 * ctrl[genes.index(pert)]
        means[pert] = ctrl + delta
    rows = {
        "G0": np.asarray([0.0, 0.8, 0.0, 0.0, 0.0], dtype=np.float32),
        "G1": np.asarray([0.8, 0.0, 0.7, 0.0, 0.0], dtype=np.float32),
        "G2": np.asarray([0.0, 0.7, 0.0, 0.9, 0.0], dtype=np.float32),
        "G3": np.asarray([0.0, 0.0, 0.6, 0.5, 0.0], dtype=np.float32),
    }
    kernel = StringKernel(gene_symbols=genes, rows=rows)
    return genes, train, means, ctrl, kernel


def test_fit_predict_shapes_and_summary() -> None:
    genes, train, means, ctrl, kernel = make_toy_problem()
    model = fit_zo1(
        gene_symbols=genes,
        train_genes=train,
        condition_means=means,
        control_mean=ctrl,
        kernel=kernel,
        config=Zo1Config(rank=2),
    )
    pred_delta = model.predict_delta("G3")
    assert pred_delta.shape == (len(genes),)
    assert np.isfinite(pred_delta).all()
    summary = model_summary(model)
    assert summary["rank_effective"] <= 2
    assert summary["n_train_perturbations"] == 3
    assert summary["feature_dim"] == 2 * len(genes)


def test_knockdown_ratio_rule_sets_target_gene() -> None:
    genes, train, means, ctrl, kernel = make_toy_problem()
    model = fit_zo1(
        gene_symbols=genes,
        train_genes=train,
        condition_means=means,
        control_mean=ctrl,
        kernel=kernel,
        config=Zo1Config(rank=2, apply_knockdown_ratio=True),
    )
    target_idx = genes.index("G3")
    pred_expr = model.predict_mean_expression("G3")
    assert pred_expr[target_idx] == pytest.approx(model.knockdown_ratio * ctrl[target_idx])
    assert model.knockdown_ratio == pytest.approx(0.5)
    assert model.predict_delta("G3")[target_idx] == pytest.approx(
        (model.knockdown_ratio - 1.0) * ctrl[target_idx]
    )


def test_knockdown_ratio_can_be_disabled() -> None:
    genes, train, means, ctrl, kernel = make_toy_problem()
    model = fit_zo1(
        gene_symbols=genes,
        train_genes=train,
        condition_means=means,
        control_mean=ctrl,
        kernel=kernel,
        config=Zo1Config(rank=2, apply_knockdown_ratio=False),
    )
    with_rule = fit_zo1(
        gene_symbols=genes,
        train_genes=train,
        condition_means=means,
        control_mean=ctrl,
        kernel=kernel,
        config=Zo1Config(rank=2, apply_knockdown_ratio=True),
    )
    assert not np.allclose(
        model.predict_delta("G3"), with_rule.predict_delta("G3")
    )
