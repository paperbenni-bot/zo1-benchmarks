"""Closed-form Zo-1 unseen-perturbation mean head (from arXiv:2612.04139v2).

This is an independent implementation of the method described in the paper and
visible in the public inference wrapper `zo1_infer.py` of the demo Space:

* Axis P analogue: x(p) = sum_q K(p, q) delta(c, q) using the STRING v12 kernel.
* Feature block: concatenate the kernel-weighted response x(p) with the kernel
  weight row K(p, :) (the two blocks exposed as `gene_feature_single` and
  `gene_weight_single` in the wrapper).
* A single ridge at lambda=1 in the rank-min(128, n_train) basis of the fitting
  responses (training perturbations only).
* Optional CRISPRi target-gene rule: the perturbed gene's own predicted level is
  set to control level * median knockdown ratio over fitting perturbations.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

from .config import (
    ZO1_APPLY_KNOCKDOWN_RATIO,
    ZO1_FEATURE_MODE,
    ZO1_RANK,
    ZO1_RIDGE_LAMBDA,
)
from .kernel import StringKernel


@dataclass
class Zo1Config:
    ridge_lambda: float = ZO1_RIDGE_LAMBDA
    rank: int = ZO1_RANK
    apply_knockdown_ratio: bool = ZO1_APPLY_KNOCKDOWN_RATIO
    feature_mode: str = ZO1_FEATURE_MODE


@dataclass
class Zo1Model:
    gene_symbols: list[str]
    train_genes: list[str]
    control_mean: np.ndarray
    baseline_mean: np.ndarray
    feature_mean: np.ndarray
    train_features: np.ndarray
    dual_weights: np.ndarray
    response_basis: np.ndarray
    knockdown_ratio: float
    config: Zo1Config
    kernel: StringKernel
    train_deltas: np.ndarray
    train_indices: np.ndarray

    def _features(self, perturbation: str) -> np.ndarray:
        krow = self.kernel.row(perturbation).astype(np.float64)
        weighted = krow[self.train_indices] @ self.train_deltas
        if self.config.feature_mode == "x_plus_kernel_row":
            return np.concatenate([weighted, krow])
        if self.config.feature_mode == "x_only":
            return weighted
        raise ValueError(f"unknown feature_mode: {self.config.feature_mode!r}")

    def predict_mean_expression(self, perturbation: str) -> np.ndarray:
        gene = perturbation.upper()
        feat = self._features(gene)
        centered = feat - self.feature_mean
        coeff = centered @ self.train_features.T @ self.dual_weights
        mu = self.baseline_mean + coeff @ self.response_basis.T
        if self.config.apply_knockdown_ratio:
            target_idx = self.gene_symbols.index(gene)
            mu = mu.copy()
            mu[target_idx] = self.knockdown_ratio * self.control_mean[target_idx]
        return mu

    def predict_delta(self, perturbation: str) -> np.ndarray:
        return self.predict_mean_expression(perturbation) - self.control_mean


def fit_zo1(
    *,
    gene_symbols: list[str],
    train_genes: list[str],
    condition_means: dict[str, np.ndarray],
    control_mean: np.ndarray,
    kernel: StringKernel,
    config: Zo1Config | None = None,
) -> Zo1Model:
    cfg = config or Zo1Config()
    genes = [g.upper() for g in gene_symbols]
    gene_to_index = {g: i for i, g in enumerate(genes)}
    train = [g.upper() for g in train_genes]
    if any(np.asarray(condition_means[g]).size == 0 for g in train):
        raise ValueError("training perturbation missing from condition means")
    train_deltas = np.stack(
        [np.asarray(condition_means[g], dtype=np.float64) - control_mean for g in train],
        axis=0,
    )
    train_expression = np.stack(
        [np.asarray(condition_means[g], dtype=np.float64) for g in train], axis=0
    )
    train_indices = np.asarray([gene_to_index[g] for g in train], dtype=np.int64)

    features = []
    for gene in train:
        krow = kernel.row(gene).astype(np.float64)
        weighted = krow[train_indices] @ train_deltas
        if cfg.feature_mode == "x_plus_kernel_row":
            features.append(np.concatenate([weighted, krow]))
        elif cfg.feature_mode == "x_only":
            features.append(weighted)
        else:
            raise ValueError(f"unknown feature_mode: {cfg.feature_mode!r}")
    f_train = np.stack(features, axis=0)
    feature_mean = f_train.mean(axis=0)
    f_centered = f_train - feature_mean

    baseline_mean = train_expression.mean(axis=0)
    y_centered = train_expression - baseline_mean
    _, singular_values, vt = np.linalg.svd(y_centered, full_matrices=False)
    rank = min(cfg.rank, int(np.sum(singular_values > 1e-12)), int(vt.shape[0]))
    if rank <= 0:
        response_basis = np.zeros((y_centered.shape[1], 0), dtype=np.float64)
    else:
        response_basis = vt[:rank].T
    coefficients = y_centered @ response_basis
    if rank == 0:
        dual_weights = np.zeros((len(train), 0), dtype=np.float64)
    else:
        gram = f_centered @ f_centered.T + cfg.ridge_lambda * np.eye(len(train))
        dual_weights = np.linalg.solve(gram, coefficients)

    ratios: list[float] = []
    for gene in train:
        idx = gene_to_index[gene]
        ctrl = float(control_mean[idx])
        if ctrl > 0.0:
            ratios.append(float(condition_means[gene][idx]) / ctrl)
    knockdown_ratio = float(np.median(ratios)) if ratios else 1.0

    return Zo1Model(
        gene_symbols=genes,
        train_genes=train,
        control_mean=np.asarray(control_mean, dtype=np.float64),
        baseline_mean=baseline_mean,
        feature_mean=feature_mean,
        train_features=f_centered,
        dual_weights=dual_weights,
        response_basis=response_basis,
        knockdown_ratio=knockdown_ratio,
        config=cfg,
        kernel=kernel,
        train_deltas=train_deltas,
        train_indices=train_indices,
    )


def model_summary(model: Zo1Model) -> dict[str, Any]:
    return {
        "method": "zo1_reimpl",
        "ridge_lambda": model.config.ridge_lambda,
        "rank_requested": model.config.rank,
        "rank_effective": int(model.response_basis.shape[1]),
        "feature_mode": model.config.feature_mode,
        "apply_knockdown_ratio": model.config.apply_knockdown_ratio,
        "knockdown_ratio": model.knockdown_ratio,
        "n_train_perturbations": len(model.train_genes),
        "feature_dim": int(model.feature_mean.shape[0]),
        "n_genes": len(model.gene_symbols),
    }
