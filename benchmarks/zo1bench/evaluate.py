"""Fit the Zo-1 unseen-perturbation mean head and evaluate a frozen scPerturBench slice."""

from __future__ import annotations

import argparse
import hashlib
import json
from dataclasses import asdict
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd

from .config import (
    ARTIFACTS_DIR,
    REPORTS_DIR,
    ZO1_FEATURE_MODE,
    ZO1_KERNEL_COMBINE,
    ZO1_RANK,
    ZO1_RIDGE_LAMBDA,
    ZO1_STRING_CONFIDENCE,
    ZO1_STRING_TOP_K,
    get_dataset_spec,
)
from .data import (
    DatasetSummary,
    ensure_dataset_h5ad,
    ensure_gears_cache,
    load_selected_cells,
    sha256_file,
    summarize_dataset,
)
from .kernel import build_string_kernel
from .method import Zo1Config, fit_zo1, model_summary
from .metrics import (
    PerturbationMetrics,
    aggregate_metrics,
    compute_deg_lists,
    evaluate_condition_pair,
)
from .splits import load_split, verify_split_manifest


def deterministic_rng_seed(*parts: str) -> int:
    raw = "|".join(parts).encode("utf-8")
    return int.from_bytes(hashlib.sha256(raw).digest()[:8], "big") % (2**32)


def synthetic_cells_from_mean(
    mean_expr: np.ndarray,
    cell_count: int,
    control_std: np.ndarray,
    seed: int,
) -> np.ndarray:
    rng = np.random.default_rng(seed)
    safe_std = np.nan_to_num(control_std, nan=0.0, posinf=0.0, neginf=0.0)
    return rng.normal(
        loc=np.asarray(mean_expr, dtype=np.float64)[None, :],
        scale=safe_std[None, :],
        size=(cell_count, mean_expr.shape[0]),
    ).astype(np.float32)


def subsample_rows(x: np.ndarray, max_rows: int, seed: int) -> np.ndarray:
    if x.shape[0] <= max_rows:
        return x
    rng = np.random.default_rng(seed)
    idx = np.sort(rng.choice(x.shape[0], size=max_rows, replace=False))
    return x[idx]


def train_baseline_predictions(
    summary: DatasetSummary,
    split: dict[str, Any],
) -> dict[str, dict[str, np.ndarray]]:
    ctrl = summary.control_mean
    train_genes = list(split["train"])
    deltas = np.stack(
        [summary.condition_means[g] - ctrl for g in train_genes], axis=0
    )
    mean_delta = np.mean(deltas, axis=0)
    prompt_prior = np.maximum(0.0, ctrl + mean_delta)
    train_mean = np.mean(
        np.stack([summary.condition_means[g] for g in train_genes], axis=0), axis=0
    )
    return {
        "control": {g: ctrl.astype(np.float64) for g in split["test"]},
        "mean_shift_prompt_prior": {g: prompt_prior.copy() for g in split["test"]},
        "train_mean": {g: train_mean.copy() for g in split["test"]},
    }


def build_result_h5ad(
    x_cells: np.ndarray,
    labels: np.ndarray,
    gene_symbols: list[str],
    test_genes: list[str],
    imputed_by_gene: dict[str, np.ndarray],
    control_std: np.ndarray,
    out_path: Path,
    mean_match: bool = True,
) -> None:
    labels = np.asarray(labels, dtype=str)
    ctrl_mask = labels == "control"
    ctrl_cells = x_cells[ctrl_mask].copy()
    var_df = pd.DataFrame(index=pd.Index(gene_symbols))
    obs_ctrl = pd.DataFrame(
        {
            "perturbation": ["control"] * ctrl_cells.shape[0],
            "Expcategory": ["control"] * ctrl_cells.shape[0],
        },
        index=[f"ctrl_{i}" for i in range(ctrl_cells.shape[0])],
    )
    parts = [ad.AnnData(X=ctrl_cells, obs=obs_ctrl, var=var_df.copy())]
    for gene in test_genes:
        idx = np.flatnonzero(labels == gene)
        truth = x_cells[idx].copy()
        n_cells = truth.shape[0]
        seed = deterministic_rng_seed("result_h5ad", gene)
        pred_cells = synthetic_cells_from_mean(
            imputed_by_gene[gene], n_cells, control_std, seed
        ).astype(np.float32)
        if mean_match:
            pred_cells = (
                pred_cells
                - pred_cells.mean(axis=0, keepdims=True)
                + np.asarray(imputed_by_gene[gene], dtype=np.float32)[None, :]
            ).astype(np.float32)
        obs_stim = pd.DataFrame(
            {"perturbation": [gene] * n_cells, "Expcategory": ["stimulated"] * n_cells},
            index=[f"{gene}_stim_{i}" for i in range(n_cells)],
        )
        obs_imp = pd.DataFrame(
            {"perturbation": [gene] * n_cells, "Expcategory": ["imputed"] * n_cells},
            index=[f"{gene}_imp_{i}" for i in range(n_cells)],
        )
        parts.append(ad.AnnData(X=truth, obs=obs_stim, var=var_df.copy()))
        parts.append(ad.AnnData(X=pred_cells, obs=obs_imp, var=var_df.copy()))
    combined = ad.concat(parts, join="inner")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    combined.write_h5ad(out_path)


def evaluate_method(
    method: str,
    predictions: dict[str, np.ndarray],
    x_cells: np.ndarray,
    labels: np.ndarray,
    test_genes: list[str],
    deg_lists: dict[str, dict[int, list[int]]],
    control_std: np.ndarray,
    dist_max_cells_100: int = 2000,
    dist_max_cells_5000: int = 150,
    wasserstein_max_cells: int = 300,
    mean_match_cells: bool = False,
) -> dict[str, Any]:
    labels = np.asarray(labels, dtype=str)
    ctrl_idx = np.flatnonzero(labels == "control")
    x_ctrl = x_cells[ctrl_idx]
    control_mean_all = x_ctrl.mean(axis=0, dtype=np.float64)
    per_condition: list[dict[str, Any]] = []
    aggregates: dict[str, Any] = {}
    for num_deg in (100, 5000):
        metrics_list: list[PerturbationMetrics] = []
        max_cells = dist_max_cells_100 if num_deg == 100 else dist_max_cells_5000
        for gene in test_genes:
            truth_idx = np.flatnonzero(labels == gene)
            truth = x_cells[truth_idx]
            n_cells = truth.shape[0]
            seed = deterministic_rng_seed(method, gene)
            pred_cells = synthetic_cells_from_mean(predictions[gene], n_cells, control_std, seed)
            if mean_match_cells:
                pred_cells = (
                    pred_cells.astype(np.float64)
                    - pred_cells.mean(axis=0, keepdims=True, dtype=np.float64)
                    + np.asarray(predictions[gene], dtype=np.float64)[None, :]
                )
            gene_idx = np.asarray(deg_lists[gene][num_deg], dtype=np.int64)
            truth_sub = truth[:, gene_idx]
            pred_sub = pred_cells[:, gene_idx]
            truth_dist = subsample_rows(
                truth_sub, max_cells, deterministic_rng_seed("truth", gene, str(num_deg))
            )
            pred_dist = subsample_rows(
                pred_sub, max_cells, deterministic_rng_seed("pred", method, gene, str(num_deg))
            )
            pred_was: np.ndarray | None = None
            truth_was: np.ndarray | None = None
            if num_deg == 100:
                n_was = min(pred_dist.shape[0], truth_dist.shape[0], wasserstein_max_cells)
                pred_was = subsample_rows(
                    pred_dist,
                    wasserstein_max_cells,
                    deterministic_rng_seed("predwas", method, gene),
                )[:n_was]
                truth_was = subsample_rows(
                    truth_dist,
                    wasserstein_max_cells,
                    deterministic_rng_seed("truthwas", gene),
                )[:n_was]
            full_pred_delta = predictions[gene] - control_mean_all
            control_sub = control_mean_all[gene_idx][None, :]
            m_dist = evaluate_condition_pair(
                perturbation=gene,
                imputed=pred_sub,
                stimulated=truth_sub,
                control=control_sub,
                full_predicted_delta=full_pred_delta,
                true_deg_indices_full=deg_lists[gene][num_deg],
                num_deg=num_deg,
                compute_wasserstein=num_deg == 100,
                imputed_dist=pred_dist,
                stimulated_dist=truth_dist,
                wasserstein_x=pred_was,
                wasserstein_y=truth_was,
            )
            record = asdict(m_dist)
            metrics_list.append(m_dist)
            per_condition.append(record)
        aggregates[str(num_deg)] = aggregate_metrics(metrics_list)
    return {"method": method, "per_condition": per_condition, "aggregates": aggregates}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--dataset", default="adamson", choices=["adamson", "papalexi", "frangieh"])
    parser.add_argument("--split", type=Path, default=None)
    parser.add_argument("--datasets-dir", type=Path, default=None)
    parser.add_argument("--write-result-h5ad", action="store_true")
    parser.add_argument(
        "--no-knockdown-ratio",
        action="store_true",
        help="Ablation: disable the CRISPRi target-gene median knockdown-ratio rule.",
    )
    parser.add_argument("--kernel-combine", default=ZO1_KERNEL_COMBINE)
    args = parser.parse_args()

    spec = get_dataset_spec(args.dataset)
    split_path = args.split or spec.split_path
    split = load_split(split_path)
    verify_split_manifest(split)
    h5ad_path = spec.h5ad_path if args.datasets_dir is None else args.datasets_dir / spec.h5ad_filename
    if not h5ad_path.exists():
        ensure_dataset_h5ad(spec)
    ensure_gears_cache()

    summary = summarize_dataset(h5ad_path)
    kernel = build_string_kernel(
        summary.gene_symbols,
        sorted(set(split["train"]) | set(split["test"])),
        combine=args.kernel_combine,
    )
    cfg = Zo1Config(
        ridge_lambda=ZO1_RIDGE_LAMBDA,
        rank=ZO1_RANK,
        apply_knockdown_ratio=not args.no_knockdown_ratio,
        feature_mode=ZO1_FEATURE_MODE,
    )
    model = fit_zo1(
        gene_symbols=summary.gene_symbols,
        train_genes=list(split["train"]),
        condition_means=summary.condition_means,
        control_mean=summary.control_mean,
        kernel=kernel,
        config=cfg,
    )
    predictions: dict[str, dict[str, np.ndarray]] = train_baseline_predictions(summary, split)
    zo1_method = "zo1_reimpl_no_ratio" if args.no_knockdown_ratio else "zo1_reimpl"
    predictions[zo1_method] = {
        gene: model.predict_mean_expression(gene) for gene in split["test"]
    }

    x_cells, labels, loaded_genes = load_selected_cells(
        h5ad_path, ["control", *split["test"]]
    )
    if loaded_genes != summary.gene_symbols:
        raise ValueError("gene order mismatch between summary and loaded cells")
    x_ctrl = x_cells[labels == "control"]
    control_std = np.std(x_ctrl, axis=0)
    control_std = np.nan_to_num(control_std, nan=0.0)
    control_mean_cells = x_ctrl.mean(axis=0, dtype=np.float64)
    predictions["control"] = {
        gene: control_mean_cells.copy() for gene in split["test"]
    }
    deg_lists = compute_deg_lists(x_cells, labels, list(split["test"]), top_k=(100, 5000))

    methods = [
        "control",
        "mean_shift_prompt_prior",
        "train_mean",
        zo1_method,
    ]
    results: dict[str, Any] = {
        "split_id": spec.split_id,
        "dataset": spec.display_name,
        "dataset_key": spec.key,
        "modality": spec.modality,
        "modality_caveat": spec.modality_caveat,
        "extra_caveats": list(spec.extra_caveats),
        "split_sha256": split["split_sha256"],
        "evaluated_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "source_hashes": {
            "h5ad_sha256": sha256_file(h5ad_path),
            "split_manifest_sha256": sha256_file(split_path),
        },
        "zo1_implementation": {
            "status": "independent from-paper reimplementation",
            "official_code_and_weights": (
                "zolabs/zo1 on Hugging Face is gated (HTTP 401 without an accepted "
                "access request/token); GitHub Zo-Labs/zo-1 contains only docs/paper "
                "and LICENSE. See docs/zo1-research.md."
            ),
            "kernel": {
                "source": "STRING v12 human protein.links.detailed",
                "channels": ["experimental", "database"],
                "combine": args.kernel_combine,
                "confidence_threshold": ZO1_STRING_CONFIDENCE,
                "top_k_neighbours": ZO1_STRING_TOP_K,
            },
            "model": model_summary(model),
        },
        "notes": {
            "metric_source": (
                "adapted scPerturBench calPerformance_genetic.py + pertpy definitions, "
                "copied from cellgemma-benchmarks/benchmarks/scperturbench/metrics.py"
            ),
            "deg_list": "Welch t-test top-k vs control computed from benchmark data (eval-only)",
            "cell_synthesis": (
                "Gaussian cells with predicted mean and control std; seeded RNG, identical "
                "to CellGemma adapted scorer"
            ),
            "cell_modes": {
                "adapted_gaussian": (
                    "CellGemma-adapted scorer: synthetic cells have random Gaussian sampling "
                    "noise around the predicted mean, matching reported CellGemma baselines."
                ),
                "mean_matched_gaussian": (
                    "Synthetic Gaussian cells recentred so their per-gene sample mean equals "
                    "the predicted condition mean exactly; mimics Zo-1 mm decoder mean "
                    "matching and removes scorer sampling noise for sharper predictions."
                ),
            },
            "subsampling": {
                "top100_distance_max_cells": 2000,
                "top5000_distance_max_cells": 150,
                "wasserstein_max_cells": 300,
            },
            "wasserstein": (
                "adapted entropic Sinkhorn on squared Euclidean cost; not upstream OTT bit-parity"
            ),
            "leakage_controls": {
                "fitting_perturbations": split["train"],
                "test_perturbations_used_for_fitting_or_tuning": False,
                "label_source": "public benchmark ground truth used only for evaluation",
            },
        },
        "methods": {},
        "methods_mean_matched": {},
    }
    prediction_cache: dict[str, dict[str, np.ndarray]] = {}
    cell_modes = [
        ("methods", "adapted_gaussian", False),
        ("methods_mean_matched", "mean_matched_gaussian", True),
    ]
    for key, cell_mode, mean_match in cell_modes:
        for method in methods:
            print(f"evaluating {cell_mode} {method}...", flush=True)
            preds = predictions[method]
            if key == "methods":
                prediction_cache[method] = preds
            res = evaluate_method(
                method,
                preds,
                x_cells,
                labels,
                list(split["test"]),
                deg_lists,
                control_std,
                mean_match_cells=mean_match,
            )
            results[key][method] = res
            print(
                cell_mode,
                method,
                json.dumps(
                    {
                        k: v.get("pearson_delta", {}).get("mean")
                        for k, v in res["aggregates"].items()
                    }
                ),
                flush=True,
            )

    REPORTS_DIR.mkdir(parents=True, exist_ok=True)
    metrics_path = REPORTS_DIR / f"zo1_{spec.split_id}_metrics.json"
    metrics_path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")

    summary_rows: list[dict[str, Any]] = []
    for cell_mode, key in (
        ("adapted_gaussian", "methods"),
        ("mean_matched_gaussian", "methods_mean_matched"),
    ):
        for method, res in results[key].items():
            for num_deg, agg in res["aggregates"].items():
                row: dict[str, Any] = {
                    "cell_mode": cell_mode,
                    "method": method,
                    "num_deg": int(num_deg),
                    "n_conditions": agg["n_conditions"],
                }
                for metric in (
                    "mse",
                    "pearson_delta",
                    "pearson_distance",
                    "edistance",
                    "sym_kldiv",
                    "deg_overlap_fraction",
                    "deg_jaccard",
                ):
                    row[f"{metric}_mean"] = agg.get(metric, {}).get("mean")
                    row[f"{metric}_std"] = agg.get(metric, {}).get("std")
                row["wasserstein_mean"] = agg.get("wasserstein", {}).get("mean")
                row["wasserstein_std"] = agg.get("wasserstein", {}).get("std")
                summary_rows.append(row)
    pd.DataFrame(summary_rows).to_csv(
        REPORTS_DIR / f"zo1_{spec.split_id}_summary.csv", index=False
    )
    per_rows: list[dict[str, Any]] = []
    for cell_mode, key in (
        ("adapted_gaussian", "methods"),
        ("mean_matched_gaussian", "methods_mean_matched"),
    ):
        for method, res in results[key].items():
            for record in res["per_condition"]:
                row = {"cell_mode": cell_mode, "method": method}
                row.update(record)
                per_rows.append(row)
    pd.DataFrame(per_rows).to_csv(
        REPORTS_DIR / f"zo1_{spec.split_id}_per_condition.csv", index=False
    )
    if args.write_result_h5ad:
        artifact_dir = ARTIFACTS_DIR / spec.split_id
        build_result_h5ad(
            x_cells,
            labels,
            summary.gene_symbols,
            list(split["test"]),
            prediction_cache[zo1_method],
            control_std,
            artifact_dir / f"result_{zo1_method}.h5ad",
            mean_match=True,
        )
    print(f"wrote {metrics_path}", flush=True)


if __name__ == "__main__":
    main()
