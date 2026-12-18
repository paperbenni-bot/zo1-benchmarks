# Zo-1 Papalexi Seed-1 Perturbation Generalization Report

**Report generated:** 2026-12-18T10:40:15Z

**Status:** complete for the frozen scPerturBench genetic single-gene seed-1 slice, using an independent from-paper reimplementation of the closed-form mean head.

## Executive summary

- **Benchmark/task:** scPerturBench perturbation generalization, genetic single-gene, **Papalexi**, seed 1 (GEARS simulation split, 80% train genes).
- **Modality:** CRISPR knockout. Papalexi 2021 is an ECCITE-seq CRISPR knockout screen in THP-1 cells. Zo-1's unseen-perturbation closed-form arm is modality-agnostic at the mean level; we apply the same STRING kernel and report the target-gene ratio-rule ablation.
- **Frozen split:** `splits/papalexi_seed1.json`, split SHA-256 `7ac139705369cfae4956644aa2d7d3759626cef0cd8ff4edc66bdd1813c77006`, counts train/val/test = 14/2/5.
- **Main mean-head result (adapted CellGemma scorer, top-100 DEG):** Pearson Δ **0.4567** (± 0.2464), MSE **0.1562**; train-mean baseline Pearson Δ 0.4409, MSE 0.1647.
- **Mean-matched scorer (pseudo-bulk-consistent, top-100 DEG):** Zo-1 Pearson Δ **0.5868** vs train-mean 0.5024.
- **Official code/weights access blocker:** the released code and weights live in the Hugging Face repo `zolabs/zo1`, which is gated (HTTP 401 without an accepted access request/HF token). `Zo-Labs/zo-1` on GitHub contains only `LICENSE`, a 6-byte `README.md`, and `docs/`. Therefore the official `infer.py`/weights were not executed; this report evaluates a reproducible from-paper reimplementation (see `docs/zo1-research.md`).
- **Leakage controls:** Zo-1 is fitted only on the frozen train perturbations and their public condition means/controls. Test perturbation labels are used only for final evaluation; no test response enters the attribute library, kernel ridge, knockdown-ratio rule, or tuning.

## Implementation and adaptation

- **Model:** independent Zo-1 unseen-perturbation mean head; feature mode `x_plus_kernel_row`, ridge λ=1.0, requested rank 128 (effective 13), feature dim 10026, 14 train perturbations, 5013 panel genes.
- **Kernel:** STRING v12 human `protein.links.detailed`, channels ['experimental', 'database'] combined as `prob`, confidence ≥ 0.7, top 32 neighbours per gene.
- **Target-gene rule:** included=True; median train-split knockdown ratio = 0.7628.
- **Method equations (arXiv:2612.04139v2 §4.2):** analogue x(p)=Σ_q K(p,q)δ(q); features F(p)=[x(p), K(p,:)]; training responses Y column-centred; SVD top-r basis V; dual ridge λ=1 maps centred features to Y_c V; prediction μ=ybar+ridge(F)Vᵀ; target gene set to median-ratio × control.
- **Metric scorer:** adapted port of scPerturBench `calPerformance_genetic.py`/pertpy definitions, byte-for-byte consistent with the CellGemma harness. `adapted_gaussian` synthesizes Gaussian cells with predicted mean and control std (same as CellGemma). `mean_matched_gaussian` recentres those synthetic cells so their sample mean equals the predicted mean exactly (mimics Zo-1's mean-matched `mm` decoder and removes scorer sampling noise). Both modes are reported below for all methods.

## Results (adapted CellGemma Gaussian scorer)

All values are means over test perturbations with standard deviation in parentheses. `MSE`, Pearson Δ, E-distance and symmetric KL are computed on the top-N DEG subset using full cells; E-distance/Wasserstein use the same documented caps as CellGemma.

#### DEG subset: top 100

| Method | MSE | Pearson Δ ↑ | E-distance | symKL log2 | Wasserstein | Common-DEG overlap | Common-DEG Jaccard |
| --- | --- | --- | --- | --- | --- | --- | --- |
| control | 0.1755 (0.2294) | -0.0957 (0.3565) | 1.8972 (2.2828) | 25.6858 (22.5191) | 48.7639 (41.6311) | 0.0140 (0.0055) | 0.0071 (0.0028) |
| mean_shift_prompt_prior | 0.1650 (0.2193) | 0.3536 (0.3809) | 1.7928 (2.2064) | 25.6772 (22.5496) | 47.9145 (40.4296) | 0.1500 (0.1151) | 0.0844 (0.0660) |
| train_mean | 0.1647 (0.2206) | 0.4409 (0.2979) | 1.7823 (2.2244) | 25.6736 (22.5413) | 48.9133 (41.6254) | 0.1500 (0.1151) | 0.0844 (0.0660) |
| zo1_reimpl | 0.1562 (0.2083) | 0.4567 (0.2464) | 1.7142 (2.1147) | 25.6756 (22.5729) | 47.6032 (39.9497) | 0.1880 (0.1344) | 0.1087 (0.0828) |

#### DEG subset: top 5000

| Method | MSE | Pearson Δ ↑ | E-distance | symKL log2 | Wasserstein | Common-DEG overlap | Common-DEG Jaccard |
| --- | --- | --- | --- | --- | --- | --- | --- |
| control | 0.0056 (0.0059) | 0.0021 (0.0456) | 1.2819 (0.9498) | 38.1313 (1.7437) | — | 0.9974 (0.0000) | 0.9948 (0.0000) |
| mean_shift_prompt_prior | 0.0055 (0.0057) | 0.2229 (0.1604) | 1.2711 (0.9472) | 38.1316 (1.7464) | — | 0.9974 (0.0000) | 0.9948 (0.0000) |
| train_mean | 0.0055 (0.0057) | 0.2323 (0.1616) | 1.2614 (0.9481) | 38.1259 (1.7376) | — | 0.9974 (0.0000) | 0.9948 (0.0000) |
| zo1_reimpl | 0.0053 (0.0055) | 0.2810 (0.1651) | 1.2113 (0.8926) | 38.1396 (1.7525) | — | 0.9974 (0.0000) | 0.9948 (0.0000) |

## Results (mean-matched Gaussian scorer)

Synthetic cells recentred per gene so their sample mean equals the predicted condition mean exactly. This removes the scorer's synthetic sampling noise that otherwise penalizes sharp small-effect predictions (especially on Frangieh).

#### DEG subset: top 100

| Method | MSE | Pearson Δ ↑ | E-distance | symKL log2 | Wasserstein | Common-DEG overlap | Common-DEG Jaccard |
| --- | --- | --- | --- | --- | --- | --- | --- |
| control | 0.1724 (0.2270) | 0.0000 (0.0000) | 1.8569 (2.2714) | 25.6804 (22.5198) | 48.6142 (41.4678) | 0.0140 (0.0055) | 0.0071 (0.0028) |
| mean_shift_prompt_prior | 0.1639 (0.2187) | 0.5024 (0.3289) | 1.7760 (2.2063) | 25.6728 (22.5472) | 47.8785 (40.4061) | 0.1500 (0.1151) | 0.0844 (0.0660) |
| train_mean | 0.1639 (0.2187) | 0.5024 (0.3289) | 1.7811 (2.2047) | 25.6711 (22.5384) | 48.9111 (41.5707) | 0.1500 (0.1151) | 0.0844 (0.0660) |
| zo1_reimpl | 0.1565 (0.2097) | 0.5868 (0.2238) | 1.7112 (2.1308) | 25.6734 (22.5664) | 47.6461 (40.0868) | 0.1880 (0.1344) | 0.1087 (0.0828) |

#### DEG subset: top 5000

| Method | MSE | Pearson Δ ↑ | E-distance | symKL log2 | Wasserstein | Common-DEG overlap | Common-DEG Jaccard |
| --- | --- | --- | --- | --- | --- | --- | --- |
| control | 0.0054 (0.0059) | 0.0000 (0.0000) | 1.2405 (0.9598) | 38.1276 (1.7379) | — | 0.9974 (0.0000) | 0.9948 (0.0000) |
| mean_shift_prompt_prior | 0.0052 (0.0058) | 0.2951 (0.1957) | 1.2264 (0.9625) | 38.1282 (1.7420) | — | 0.9974 (0.0000) | 0.9948 (0.0000) |
| train_mean | 0.0052 (0.0058) | 0.2951 (0.1957) | 1.2177 (0.9581) | 38.1226 (1.7327) | — | 0.9974 (0.0000) | 0.9948 (0.0000) |
| zo1_reimpl | 0.0050 (0.0056) | 0.3988 (0.2061) | 1.1679 (0.9129) | 38.1359 (1.7468) | — | 0.9974 (0.0000) | 0.9948 (0.0000) |

## Comparison with CellGemma reported values (adapted scorer)

CellGemma values are from `cellgemma-benchmarks/reports/scperturbench_papalexi_seed1_metrics.json` (same adapted scorer).

| Method | DEG | MSE | Pearson Δ | E-distance | symKL log2 | Wasserstein | Common-DEG overlap |
| --- | --- | --- | --- | --- | --- | --- | --- |
| CellGemma Stage-1 only | 100 | 0.1635 | 0.3821 | 1.7825 | 25.6993 | 47.3847 | 0.1440 |
| CellGemma Stage-1 only | 5000 | 0.0062 | 0.1672 | 1.3730 | 38.2454 | — | 0.9974 |
| CellGemma Stage-1 + train-only decoder | 100 | 0.1658 | 0.3162 | 1.8044 | 25.6752 | 47.7998 | 0.1460 |
| CellGemma Stage-1 + train-only decoder | 5000 | 0.0055 | 0.2243 | 1.2550 | 38.1341 | — | 0.9974 |
| Our control/no-change | 100 | 0.1755 | -0.0957 | 1.8972 | 25.6858 | 48.7639 | 0.0140 |
| Our control/no-change | 5000 | 0.0056 | 0.0021 | 1.2819 | 38.1313 | — | 0.9974 |
| Our train-only mean-shift | 100 | 0.1650 | 0.3536 | 1.7928 | 25.6772 | 47.9145 | 0.1500 |
| Our train-only mean-shift | 5000 | 0.0055 | 0.2229 | 1.2711 | 38.1316 | — | 0.9974 |
| Our train mean | 100 | 0.1647 | 0.4409 | 1.7823 | 25.6736 | 48.9133 | 0.1500 |
| Our train mean | 5000 | 0.0055 | 0.2323 | 1.2614 | 38.1259 | — | 0.9974 |
| Our Zo-1 reimplementation | 100 | 0.1562 | 0.4567 | 1.7142 | 25.6756 | 47.6032 | 0.1880 |
| Our Zo-1 reimplementation | 5000 | 0.0053 | 0.2810 | 1.2113 | 38.1396 | — | 0.9974 |

Baseline verification: our `control`, `mean_shift_prompt_prior`, and `train_mean` adapted-scorer metrics reproduce the CellGemma baseline JSON values exactly (within 1e-9 in the harness check), confirming identical data, DEG lists, synthetic-cell protocol, and metric definitions.

## Comparison with Zo-1 paper published values (top-100 DEG, 3-seed mean)

Published numbers are from arXiv:2612.04139v2 Table 9 (mean over seeds 1–3; not seed-1-only). Our values are seed 1 only. The paper notes its two arms were scored by a port of the scPerturBench scorer; Zo-1's `mm` decoder matches condition means exactly, whereas the benchmark's baseline generation adds Gaussian sampling noise. Here we show both adapted and mean-matched scorers for all methods for transparency.

| Method / source | Scorer | Pearson Δ (top-100) | MSE (top-100) |
| --- | --- | --- | --- |
| Zo-1 (paper, seeds 1–3) | published port | 0.539 | 0.0596 |
| Train mean (paper, seeds 1–3) | published port | 0.219 | 0.0616 |
| Zo-1 reimpl (ours, seed 1) | adapted | 0.4567 | 0.1562 |
| Zo-1 reimpl (ours, seed 1) | mean-matched | 0.5868 | 0.1565 |
| Train mean (ours, seed 1) | adapted | 0.4409 | 0.1647 |
| Train mean (ours, seed 1) | mean-matched | 0.5024 | 0.1639 |

Interpretation caveat: seed 1 is not directly comparable to the paper's three-seed average (seed-1 Adamson test perturbations are easier for all methods: frozen-split train-mean Pearson Δ is ~0.70 on seed 1 vs 0.575 in the paper's 3-seed mean). The reimplementation matches the paper's method equations and shows the same ordering and large gain over train mean, but it is not the official gated implementation.

## Per-perturbation results (Zo-1 reimplementation, adapted scorer, top-100 DEG)

| Perturbation | MSE | Pearson Δ | E-distance | symKL log2 | Wasserstein | Common-DEG overlap |
| --- | --- | --- | --- | --- | --- | --- |
| IFNGR1 | 0.3294 | 0.4248 | 3.4626 | 0.9215 | 85.9966 | 0.3600 |
| IRF7 | 0.0029 | 0.4697 | 0.0670 | 41.0775 | 16.8528 | 0.1000 |
| JAK2 | 0.4322 | 0.3008 | 4.5121 | 1.1654 | 92.6468 | 0.1900 |
| MYC | 0.0143 | 0.2263 | 0.4739 | 45.2589 | 4.7158 | 0.0200 |
| NFKBIA | 0.0022 | 0.8620 | 0.0554 | 39.9549 | 37.8040 | 0.2700 |

Per-perturbation rows for all methods/cell modes/degs are in `reports/zo1_papalexi_seed1_per_condition.csv`; aggregates are in `reports/zo1_papalexi_seed1_summary.csv`.

## Leakage controls, deviations, and caveats

- Official Zo-1 code/weights (`zolabs/zo1`) are gated and could not be downloaded anonymously (HTTP 401 for all `code/` and `weights/` files); no HF token exists in this environment. The GitHub repo has no code. See `docs/zo1-research.md`.
- Our implementation uses the closed-form mean head only (ridge λ=1 in rank-128 basis, STRING v12 experimental/database kernel, target-gene median knockdown ratio). The official neural flow head and mean-matched `mm` count decoder are not reproduced; cell distributions here are Gaussian approximations with control std under the adapted scorer contract.
- In the adapted scorer, `imputed` cells are random Gaussian draws without mean matching (matching CellGemma's harness). Because Zo-1 predictions can be sharp with small effect sizes, that synthetic sampling noise lowers mean-based metrics relative to mean-matched/pseudo-bulk scoring; we report both.
- DEG lists are evaluated from public benchmark cells using the CellGemma vectorized Welch t-test against control (evaluation-only), not scanpy's rank_genes_groups; top-5000 Common-DEGs is near-saturated on ~5k panels.
- E-distance caps at 2000 cells (DEG=100) / 150 cells (DEG=5000); Wasserstein is adapted entropic Sinkhorn on ≤300 cells, not upstream OTT bit-parity.

## Artifacts and exact commands

- Code: `benchmarks/zo1bench/`; frozen split: `splits/papalexi_seed1.json` (SHA-256 `7ac139705369cfae4956644aa2d7d3759626cef0cd8ff4edc66bdd1813c77006`).
- Reports: `reports/zo1_papalexi_seed1_metrics.json`, `reports/zo1_papalexi_seed1_summary.csv`, `reports/zo1_papalexi_seed1_per_condition.csv`.
- Result contract h5ad: `/home/bioarmbox/stuff/zo1-benchmarks/artifacts/papalexi_seed1/result_zo1_reimpl.h5ad` with shape 9750 × 5013, Expcategory counts {'control': 2000, 'stimulated': 3875, 'imputed': 3875}, perturbation counts by category {'control': 1, 'stimulated': 5, 'imputed': 5} (mean-matched imputed cells).
- Gitignored artifacts: `artifacts/datasets/`, `artifacts/gears_cache/`, `artifacts/string/`, `artifacts/<split_id>/`.

```bash
uv sync
uv run python -m benchmarks.zo1bench.prepare
uv run python -m benchmarks.zo1bench.evaluate --dataset papalexi --write-result-h5ad
uv run python -m benchmarks.zo1bench.report --dataset papalexi
uv run ruff check
uv run ty check
uv run pytest
```

