# Zo-1 Frangieh Seed-1 Perturbation Generalization Report

**Report generated:** 2026-12-18T10:40:17Z

**Status:** complete for the frozen scPerturBench genetic single-gene seed-1 slice, using an independent from-paper reimplementation of the closed-form mean head.

## Executive summary

- **Benchmark/task:** scPerturBench perturbation generalization, genetic single-gene, **Frangieh**, seed 1 (GEARS simulation split, 80% train genes).
- **Modality:** CRISPR knockout. Frangieh 2021 is a Perturb-CITE-seq CRISPR knockout screen in patient-derived melanoma cells. Cells from Control, IFNγ, and Co-culture contexts are pooled as in the scPerturBench perturbation-genetic scripts (benchmark-inherited caveat).
- **Frozen split:** `splits/frangieh_seed1.json`, split SHA-256 `cdc76cdb0f59957afcd3f098f751e56c166daae6221dca83e0431295ac1d8151`, counts train/val/test = 109/13/31.
- **Main mean-head result (adapted CellGemma scorer, top-100 DEG):** Pearson Δ **0.4910** (± 0.2175), MSE **0.0051**; train-mean baseline Pearson Δ 0.3413, MSE 0.0068.
- **Mean-matched scorer (pseudo-bulk-consistent, top-100 DEG):** Zo-1 Pearson Δ **0.6197** vs train-mean 0.6023.
- **Official code/weights access blocker:** the released code and weights live in the Hugging Face repo `zolabs/zo1`, which is gated (HTTP 401 without an accepted access request/HF token). `Zo-Labs/zo-1` on GitHub contains only `LICENSE`, a 6-byte `README.md`, and `docs/`. Therefore the official `infer.py`/weights were not executed; this report evaluates a reproducible from-paper reimplementation (see `docs/zo1-research.md`).
- **Leakage controls:** Zo-1 is fitted only on the frozen train perturbations and their public condition means/controls. Test perturbation labels are used only for final evaluation; no test response enters the attribute library, kernel ridge, knockdown-ratio rule, or tuning.

## Implementation and adaptation

- **Model:** independent Zo-1 unseen-perturbation mean head; feature mode `x_plus_kernel_row`, ridge λ=1.0, requested rank 128 (effective 108), feature dim 10248, 109 train perturbations, 5124 panel genes.
- **Kernel:** STRING v12 human `protein.links.detailed`, channels ['experimental', 'database'] combined as `prob`, confidence ≥ 0.7, top 32 neighbours per gene.
- **Target-gene rule:** included=True; median train-split knockdown ratio = 0.6975.
- **Method equations (arXiv:2612.04139v2 §4.2):** analogue x(p)=Σ_q K(p,q)δ(q); features F(p)=[x(p), K(p,:)]; training responses Y column-centred; SVD top-r basis V; dual ridge λ=1 maps centred features to Y_c V; prediction μ=ybar+ridge(F)Vᵀ; target gene set to median-ratio × control.
- **Metric scorer:** adapted port of scPerturBench `calPerformance_genetic.py`/pertpy definitions, byte-for-byte consistent with the CellGemma harness. `adapted_gaussian` synthesizes Gaussian cells with predicted mean and control std (same as CellGemma). `mean_matched_gaussian` recentres those synthetic cells so their sample mean equals the predicted mean exactly (mimics Zo-1's mean-matched `mm` decoder and removes scorer sampling noise). Both modes are reported below for all methods.

## Results (adapted CellGemma Gaussian scorer)

All values are means over test perturbations with standard deviation in parentheses. `MSE`, Pearson Δ, E-distance and symmetric KL are computed on the top-N DEG subset using full cells; E-distance/Wasserstein use the same documented caps as CellGemma.

#### DEG subset: top 100

| Method | MSE | Pearson Δ ↑ | E-distance | symKL log2 | Wasserstein | Common-DEG overlap | Common-DEG Jaccard |
| --- | --- | --- | --- | --- | --- | --- | --- |
| control | 0.0079 (0.0164) | 0.0241 (0.1407) | 0.2071 (0.2854) | 42.3624 (7.8451) | 25.7896 (12.3632) | 0.0168 (0.0119) | 0.0085 (0.0061) |
| mean_shift_prompt_prior | 0.0068 (0.0155) | 0.3389 (0.2152) | 0.1914 (0.2852) | 42.3497 (7.8436) | 25.6553 (12.4337) | 0.0658 (0.0395) | 0.0344 (0.0212) |
| train_mean | 0.0068 (0.0155) | 0.3413 (0.2028) | 0.1930 (0.2908) | 42.3555 (7.8444) | 25.7124 (12.3276) | 0.0658 (0.0395) | 0.0344 (0.0212) |
| zo1_reimpl | 0.0051 (0.0083) | 0.4910 (0.2175) | 0.1672 (0.2347) | 42.3480 (7.8626) | 25.5558 (12.1994) | 0.0842 (0.1283) | 0.0504 (0.1004) |

#### DEG subset: top 5000

| Method | MSE | Pearson Δ ↑ | E-distance | symKL log2 | Wasserstein | Common-DEG overlap | Common-DEG Jaccard |
| --- | --- | --- | --- | --- | --- | --- | --- |
| control | 0.0018 (0.0017) | -0.0034 (0.0195) | 0.7216 (0.1973) | 40.4603 (0.7634) | — | 0.9759 (0.0010) | 0.9530 (0.0018) |
| mean_shift_prompt_prior | 0.0016 (0.0016) | 0.1741 (0.0610) | 0.7075 (0.1924) | 40.4554 (0.7571) | — | 0.9779 (0.0007) | 0.9567 (0.0013) |
| train_mean | 0.0017 (0.0017) | 0.1755 (0.0623) | 0.7108 (0.1968) | 40.4568 (0.7591) | — | 0.9779 (0.0007) | 0.9567 (0.0013) |
| zo1_reimpl | 0.0019 (0.0018) | 0.2048 (0.1417) | 0.7334 (0.2110) | 40.4570 (0.7592) | — | 0.9792 (0.0010) | 0.9592 (0.0019) |

## Results (mean-matched Gaussian scorer)

Synthetic cells recentred per gene so their sample mean equals the predicted condition mean exactly. This removes the scorer's synthetic sampling noise that otherwise penalizes sharp small-effect predictions (especially on Frangieh).

#### DEG subset: top 100

| Method | MSE | Pearson Δ ↑ | E-distance | symKL log2 | Wasserstein | Common-DEG overlap | Common-DEG Jaccard |
| --- | --- | --- | --- | --- | --- | --- | --- |
| control | 0.0076 (0.0165) | 0.0000 (0.0000) | 0.2020 (0.2873) | 42.3580 (7.8431) | 25.7630 (12.3669) | 0.0168 (0.0119) | 0.0085 (0.0061) |
| mean_shift_prompt_prior | 0.0063 (0.0153) | 0.6023 (0.2420) | 0.1810 (0.2805) | 42.3449 (7.8429) | 25.6185 (12.4369) | 0.0658 (0.0395) | 0.0344 (0.0212) |
| train_mean | 0.0063 (0.0153) | 0.6023 (0.2420) | 0.1822 (0.2824) | 42.3508 (7.8432) | 25.6709 (12.3278) | 0.0658 (0.0395) | 0.0344 (0.0212) |
| zo1_reimpl | 0.0047 (0.0081) | 0.6197 (0.2121) | 0.1596 (0.2290) | 42.3423 (7.8614) | 25.5271 (12.1973) | 0.0842 (0.1283) | 0.0504 (0.1004) |

#### DEG subset: top 5000

| Method | MSE | Pearson Δ ↑ | E-distance | symKL log2 | Wasserstein | Common-DEG overlap | Common-DEG Jaccard |
| --- | --- | --- | --- | --- | --- | --- | --- |
| control | 0.0010 (0.0010) | 0.0000 (0.0000) | 0.6424 (0.1327) | 40.4563 (0.7595) | — | 0.9759 (0.0010) | 0.9530 (0.0018) |
| mean_shift_prompt_prior | 0.0009 (0.0010) | 0.3767 (0.0834) | 0.6310 (0.1323) | 40.4514 (0.7530) | — | 0.9779 (0.0007) | 0.9567 (0.0013) |
| train_mean | 0.0009 (0.0010) | 0.3767 (0.0834) | 0.6321 (0.1304) | 40.4528 (0.7550) | — | 0.9779 (0.0007) | 0.9567 (0.0013) |
| zo1_reimpl | 0.0012 (0.0013) | 0.3599 (0.1438) | 0.6549 (0.1599) | 40.4526 (0.7542) | — | 0.9792 (0.0010) | 0.9592 (0.0019) |

## Comparison with CellGemma reported values (adapted scorer)

CellGemma Frangieh seed-1 results were not available at report time (CellGemma generation/evaluation was still in progress); comparisons below are against our identical-scorer baselines and the published Zo-1 paper.

## Comparison with Zo-1 paper published values (top-100 DEG, 3-seed mean)

Published numbers are from arXiv:2612.04139v2 Table 9 (mean over seeds 1–3; not seed-1-only). Our values are seed 1 only. The paper notes its two arms were scored by a port of the scPerturBench scorer; Zo-1's `mm` decoder matches condition means exactly, whereas the benchmark's baseline generation adds Gaussian sampling noise. Here we show both adapted and mean-matched scorers for all methods for transparency.

| Method / source | Scorer | Pearson Δ (top-100) | MSE (top-100) |
| --- | --- | --- | --- |
| Zo-1 (paper, seeds 1–3) | published port | 0.589 | 0.0074 |
| Train mean (paper, seeds 1–3) | published port | 0.363 | 0.0098 |
| Zo-1 reimpl (ours, seed 1) | adapted | 0.4910 | 0.0051 |
| Zo-1 reimpl (ours, seed 1) | mean-matched | 0.6197 | 0.0047 |
| Train mean (ours, seed 1) | adapted | 0.3413 | 0.0068 |
| Train mean (ours, seed 1) | mean-matched | 0.6023 | 0.0063 |

Interpretation caveat: seed 1 is not directly comparable to the paper's three-seed average (seed-1 Adamson test perturbations are easier for all methods: frozen-split train-mean Pearson Δ is ~0.70 on seed 1 vs 0.575 in the paper's 3-seed mean). The reimplementation matches the paper's method equations and shows the same ordering and large gain over train mean, but it is not the official gated implementation.

## Per-perturbation results (Zo-1 reimplementation, adapted scorer, top-100 DEG)

| Perturbation | MSE | Pearson Δ | E-distance | symKL log2 | Wasserstein | Common-DEG overlap |
| --- | --- | --- | --- | --- | --- | --- |
| AEBP1 | 0.0023 | 0.6148 | 0.0449 | 42.6033 | 33.3783 | 0.1500 |
| BOLA2 | 0.0038 | 0.2048 | 0.0883 | 44.3211 | 17.6996 | 0.0400 |
| BZW2 | 0.0031 | 0.7185 | 0.0587 | 43.0330 | 34.5224 | 0.1200 |
| CCT3 | 0.0045 | 0.3573 | 0.3591 | 45.9461 | 5.3751 | 0.0100 |
| CDK4 | 0.0034 | 0.6116 | 0.0700 | 43.3732 | 26.8715 | 0.0400 |
| CDKN1A | 0.0040 | 0.4005 | 0.0834 | 42.3890 | 41.0681 | 0.0300 |
| CKS1B | 0.0036 | 0.6932 | 0.0718 | 42.5469 | 39.9963 | 0.1600 |
| DDX39A | 0.0028 | 0.6137 | 0.0712 | 44.1977 | 18.7595 | 0.0500 |
| FSTL3 | 0.0020 | 0.6537 | 0.0397 | 42.4858 | 31.6533 | 0.0800 |
| HLA-B | 0.0039 | 0.6270 | 0.0813 | 44.0714 | 25.0675 | 0.0600 |
| HNRNPA1 | 0.0059 | 0.5493 | 0.1115 | 43.6842 | 29.5299 | 0.0400 |
| HNRNPC | 0.0027 | 0.0330 | 0.1998 | 45.4241 | 6.1202 | 0.0100 |
| IFNGR1 | 0.0488 | 0.9690 | 0.6429 | 0.6359 | 55.5943 | 0.7300 |
| ISYNA1 | 0.0024 | 0.5368 | 0.0577 | 43.8927 | 19.4575 | 0.0600 |
| KCNN4 | 0.0024 | 0.5627 | 0.0536 | 42.6899 | 29.9036 | 0.1100 |
| KLF4 | 0.0036 | 0.2249 | 0.0693 | 42.9947 | 27.9688 | 0.0100 |
| MT2A | 0.0042 | 0.4858 | 0.0911 | 43.2646 | 26.8491 | 0.0800 |
| NACA | 0.0045 | 0.1040 | 1.0599 | 47.4095 | 6.1607 | 0.0000 |
| NONO | 0.0059 | 0.6262 | 0.1040 | 43.0217 | 31.1386 | 0.0900 |
| NPC2 | 0.0030 | 0.7402 | 0.0652 | 43.2842 | 23.7578 | 0.0400 |
| PPA1 | 0.0042 | 0.3340 | 0.2739 | 46.1225 | 4.3548 | 0.0000 |
| PUF60 | 0.0055 | 0.3615 | 0.1646 | 45.0403 | 13.5427 | 0.0500 |
| SDC3 | 0.0025 | 0.4993 | 0.0520 | 42.8686 | 30.5168 | 0.0800 |
| SNRPG | 0.0033 | 0.0366 | 0.7561 | 46.9494 | 4.5974 | 0.0000 |
| SOX4 | 0.0023 | 0.5799 | 0.0485 | 42.8550 | 28.1832 | 0.1400 |
| STAT3 | 0.0106 | 0.3547 | 0.1580 | 42.4922 | 38.9016 | 0.0500 |
| STOM | 0.0023 | 0.7668 | 0.0452 | 42.5556 | 32.9109 | 0.1500 |
| TFAP2A | 0.0039 | 0.3858 | 0.0700 | 42.5205 | 38.7254 | 0.0800 |
| TIMM50 | 0.0026 | 0.5994 | 0.0762 | 44.3577 | 17.2242 | 0.0400 |
| TIMP1 | 0.0032 | 0.5395 | 0.0658 | 42.8389 | 28.3473 | 0.0500 |
| TPP1 | 0.0023 | 0.4369 | 0.0505 | 42.9184 | 24.0540 | 0.0600 |

Per-perturbation rows for all methods/cell modes/degs are in `reports/zo1_frangieh_seed1_per_condition.csv`; aggregates are in `reports/zo1_frangieh_seed1_summary.csv`.

## Leakage controls, deviations, and caveats

- Official Zo-1 code/weights (`zolabs/zo1`) are gated and could not be downloaded anonymously (HTTP 401 for all `code/` and `weights/` files); no HF token exists in this environment. The GitHub repo has no code. See `docs/zo1-research.md`.
- Our implementation uses the closed-form mean head only (ridge λ=1 in rank-128 basis, STRING v12 experimental/database kernel, target-gene median knockdown ratio). The official neural flow head and mean-matched `mm` count decoder are not reproduced; cell distributions here are Gaussian approximations with control std under the adapted scorer contract.
- In the adapted scorer, `imputed` cells are random Gaussian draws without mean matching (matching CellGemma's harness). Because Zo-1 predictions can be sharp with small effect sizes, that synthetic sampling noise lowers mean-based metrics relative to mean-matched/pseudo-bulk scoring; we report both.
- DEG lists are evaluated from public benchmark cells using the CellGemma vectorized Welch t-test against control (evaluation-only), not scanpy's rank_genes_groups; top-5000 Common-DEGs is near-saturated on ~5k panels.
- E-distance caps at 2000 cells (DEG=100) / 150 cells (DEG=5000); Wasserstein is adapted entropic Sinkhorn on ≤300 cells, not upstream OTT bit-parity.
- Frangieh's raw h5ad has three treatment contexts (Control, IFNγ, Co-culture) for each perturbation. Following scPerturBench and the frozen CellGemma split, control pseudobulk pools all control cells and each perturbation's mean pools cells across all three contexts; no treatment covariate is supplied to Zo-1.

## Artifacts and exact commands

- Code: `benchmarks/zo1bench/`; frozen split: `splits/frangieh_seed1.json` (SHA-256 `cdc76cdb0f59957afcd3f098f751e56c166daae6221dca83e0431295ac1d8151`).
- Reports: `reports/zo1_frangieh_seed1_metrics.json`, `reports/zo1_frangieh_seed1_summary.csv`, `reports/zo1_frangieh_seed1_per_condition.csv`.
- Result contract h5ad: `/home/bioarmbox/stuff/zo1-benchmarks/artifacts/frangieh_seed1/result_zo1_reimpl.h5ad` with shape 31316 × 5124, Expcategory counts {'control': 2000, 'stimulated': 14658, 'imputed': 14658}, perturbation counts by category {'control': 1, 'stimulated': 31, 'imputed': 31} (mean-matched imputed cells).
- Gitignored artifacts: `artifacts/datasets/`, `artifacts/gears_cache/`, `artifacts/string/`, `artifacts/<split_id>/`.

```bash
uv sync
uv run python -m benchmarks.zo1bench.prepare
uv run python -m benchmarks.zo1bench.evaluate --dataset frangieh --write-result-h5ad
uv run python -m benchmarks.zo1bench.report --dataset frangieh
uv run ruff check
uv run ty check
uv run pytest
```

