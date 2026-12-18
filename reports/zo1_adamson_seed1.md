# Zo-1 Adamson Seed-1 Perturbation Generalization Report

**Report generated:** 2026-12-18T10:40:14Z

**Status:** complete for the frozen scPerturBench genetic single-gene seed-1 slice, using an independent from-paper reimplementation of the closed-form mean head.

## Executive summary

- **Benchmark/task:** scPerturBench perturbation generalization, genetic single-gene, **Adamson**, seed 1 (GEARS simulation split, 80% train genes).
- **Modality:** CRISPRi knockdown. Adamson is CRISPRi Perturb-seq in K562 cells; Zo-1's unseen-perturbation arm uses the STRING v12 kernel and the CRISPRi target-gene knockdown rule.
- **Frozen split:** `splits/adamson_seed1.json`, split SHA-256 `5924b3c7dbd22f8612bfd46d3ffe9fb1bda85b6086f01900827ac6d41cfc2d35`, counts train/val/test = 52/6/15.
- **Main mean-head result (adapted CellGemma scorer, top-100 DEG):** Pearson Δ **0.8173** (± 0.1912), MSE **0.0352**; train-mean baseline Pearson Δ 0.6968, MSE 0.0794.
- **Mean-matched scorer (pseudo-bulk-consistent, top-100 DEG):** Zo-1 Pearson Δ **0.8301** vs train-mean 0.7364.
- **Official code/weights access blocker:** the released code and weights live in the Hugging Face repo `zolabs/zo1`, which is gated (HTTP 401 without an accepted access request/HF token). `Zo-Labs/zo-1` on GitHub contains only `LICENSE`, a 6-byte `README.md`, and `docs/`. Therefore the official `infer.py`/weights were not executed; this report evaluates a reproducible from-paper reimplementation (see `docs/zo1-research.md`).
- **Leakage controls:** Zo-1 is fitted only on the frozen train perturbations and their public condition means/controls. Test perturbation labels are used only for final evaluation; no test response enters the attribute library, kernel ridge, knockdown-ratio rule, or tuning.

## Implementation and adaptation

- **Model:** independent Zo-1 unseen-perturbation mean head; feature mode `x_plus_kernel_row`, ridge λ=1.0, requested rank 128 (effective 51), feature dim 10086, 52 train perturbations, 5043 panel genes.
- **Kernel:** STRING v12 human `protein.links.detailed`, channels ['experimental', 'database'] combined as `prob`, confidence ≥ 0.7, top 32 neighbours per gene.
- **Target-gene rule:** included=True; median train-split knockdown ratio = 0.1888.
- **Method equations (arXiv:2612.04139v2 §4.2):** analogue x(p)=Σ_q K(p,q)δ(q); features F(p)=[x(p), K(p,:)]; training responses Y column-centred; SVD top-r basis V; dual ridge λ=1 maps centred features to Y_c V; prediction μ=ybar+ridge(F)Vᵀ; target gene set to median-ratio × control.
- **Metric scorer:** adapted port of scPerturBench `calPerformance_genetic.py`/pertpy definitions, byte-for-byte consistent with the CellGemma harness. `adapted_gaussian` synthesizes Gaussian cells with predicted mean and control std (same as CellGemma). `mean_matched_gaussian` recentres those synthetic cells so their sample mean equals the predicted mean exactly (mimics Zo-1's mean-matched `mm` decoder and removes scorer sampling noise). Both modes are reported below for all methods.

## Results (adapted CellGemma Gaussian scorer)

All values are means over test perturbations with standard deviation in parentheses. `MSE`, Pearson Δ, E-distance and symmetric KL are computed on the top-N DEG subset using full cells; E-distance/Wasserstein use the same documented caps as CellGemma.

#### DEG subset: top 100

| Method | MSE | Pearson Δ ↑ | E-distance | symKL log2 | Wasserstein | Common-DEG overlap | Common-DEG Jaccard |
| --- | --- | --- | --- | --- | --- | --- | --- |
| control | 0.1050 (0.1137) | 0.0005 (0.1384) | 1.3728 (1.2526) | 19.6437 (20.8159) | 38.0891 (19.3140) | 0.0187 (0.0130) | 0.0095 (0.0066) |
| mean_shift_prompt_prior | 0.0791 (0.0919) | 0.7030 (0.2150) | 1.0643 (1.0453) | 19.5775 (20.8705) | 35.8934 (17.3293) | 0.2960 (0.1459) | 0.1819 (0.1033) |
| train_mean | 0.0794 (0.0914) | 0.6968 (0.2272) | 1.0680 (1.0387) | 19.5823 (20.8717) | 35.8830 (17.4574) | 0.2960 (0.1459) | 0.1819 (0.1033) |
| zo1_reimpl | 0.0352 (0.0391) | 0.8173 (0.1912) | 0.5278 (0.5074) | 19.4565 (21.0003) | 32.7408 (13.7577) | 0.4060 (0.1913) | 0.2729 (0.1638) |

#### DEG subset: top 5000

| Method | MSE | Pearson Δ ↑ | E-distance | symKL log2 | Wasserstein | Common-DEG overlap | Common-DEG Jaccard |
| --- | --- | --- | --- | --- | --- | --- | --- |
| control | 0.0041 (0.0043) | 0.0002 (0.0198) | 1.0579 (0.7429) | 37.6748 (0.6749) | — | 0.9914 (0.0000) | 0.9829 (0.0000) |
| mean_shift_prompt_prior | 0.0031 (0.0034) | 0.4837 (0.1780) | 0.8921 (0.5834) | 37.6759 (0.6754) | — | 0.9914 (0.0000) | 0.9829 (0.0000) |
| train_mean | 0.0031 (0.0034) | 0.4811 (0.1778) | 0.8985 (0.5916) | 37.6767 (0.6726) | — | 0.9914 (0.0000) | 0.9829 (0.0000) |
| zo1_reimpl | 0.0018 (0.0013) | 0.6180 (0.2213) | 0.6651 (0.2389) | 37.6786 (0.6761) | — | 0.9919 (0.0005) | 0.9839 (0.0010) |

## Results (mean-matched Gaussian scorer)

Synthetic cells recentred per gene so their sample mean equals the predicted condition mean exactly. This removes the scorer's synthetic sampling noise that otherwise penalizes sharp small-effect predictions (especially on Frangieh).

#### DEG subset: top 100

| Method | MSE | Pearson Δ ↑ | E-distance | symKL log2 | Wasserstein | Common-DEG overlap | Common-DEG Jaccard |
| --- | --- | --- | --- | --- | --- | --- | --- |
| control | 0.1044 (0.1135) | 0.0000 (0.0000) | 1.3646 (1.2517) | 19.6401 (20.8145) | 38.0415 (19.2994) | 0.0187 (0.0130) | 0.0095 (0.0066) |
| mean_shift_prompt_prior | 0.0787 (0.0911) | 0.7364 (0.2248) | 1.0589 (1.0378) | 19.5751 (20.8695) | 35.8456 (17.2704) | 0.2960 (0.1459) | 0.1819 (0.1033) |
| train_mean | 0.0787 (0.0911) | 0.7364 (0.2248) | 1.0582 (1.0362) | 19.5792 (20.8718) | 35.8387 (17.4439) | 0.2960 (0.1459) | 0.1819 (0.1033) |
| zo1_reimpl | 0.0348 (0.0389) | 0.8301 (0.1899) | 0.5213 (0.5079) | 19.4542 (20.9992) | 32.6982 (13.7513) | 0.4060 (0.1913) | 0.2729 (0.1638) |

#### DEG subset: top 5000

| Method | MSE | Pearson Δ ↑ | E-distance | symKL log2 | Wasserstein | Common-DEG overlap | Common-DEG Jaccard |
| --- | --- | --- | --- | --- | --- | --- | --- |
| control | 0.0040 (0.0043) | 0.0000 (0.0000) | 1.0315 (0.7435) | 37.6723 (0.6741) | — | 0.9914 (0.0000) | 0.9829 (0.0000) |
| mean_shift_prompt_prior | 0.0030 (0.0033) | 0.5746 (0.2098) | 0.8637 (0.5820) | 37.6731 (0.6744) | — | 0.9914 (0.0000) | 0.9829 (0.0000) |
| train_mean | 0.0030 (0.0033) | 0.5746 (0.2098) | 0.8707 (0.5891) | 37.6738 (0.6717) | — | 0.9914 (0.0000) | 0.9829 (0.0000) |
| zo1_reimpl | 0.0016 (0.0013) | 0.6759 (0.2174) | 0.6366 (0.2432) | 37.6760 (0.6752) | — | 0.9919 (0.0005) | 0.9839 (0.0010) |

## Comparison with CellGemma reported values (adapted scorer)

CellGemma values are from `cellgemma-benchmarks/reports/scperturbench_adamson_seed1_metrics.json` (same adapted scorer).

| Method | DEG | MSE | Pearson Δ | E-distance | symKL log2 | Wasserstein | Common-DEG overlap |
| --- | --- | --- | --- | --- | --- | --- | --- |
| CellGemma Stage-1 only | 100 | 0.0598 | 0.6229 | 0.8615 | 20.0025 | 34.7440 | 0.1907 |
| CellGemma Stage-1 only | 5000 | 0.0044 | 0.4108 | 1.1456 | 39.5256 | — | 0.9915 |
| CellGemma Stage-1 + train-only decoder | 100 | 0.0789 | 0.6939 | 1.0634 | 19.5814 | 36.1414 | 0.2880 |
| CellGemma Stage-1 + train-only decoder | 5000 | 0.0031 | 0.4826 | 0.8947 | 37.6774 | — | 0.9921 |
| Our control/no-change | 100 | 0.1050 | 0.0005 | 1.3728 | 19.6437 | 38.0891 | 0.0187 |
| Our control/no-change | 5000 | 0.0041 | 0.0002 | 1.0579 | 37.6748 | — | 0.9914 |
| Our train-only mean-shift | 100 | 0.0791 | 0.7030 | 1.0643 | 19.5775 | 35.8934 | 0.2960 |
| Our train-only mean-shift | 5000 | 0.0031 | 0.4837 | 0.8921 | 37.6759 | — | 0.9914 |
| Our train mean | 100 | 0.0794 | 0.6968 | 1.0680 | 19.5823 | 35.8830 | 0.2960 |
| Our train mean | 5000 | 0.0031 | 0.4811 | 0.8985 | 37.6767 | — | 0.9914 |
| Our Zo-1 reimplementation | 100 | 0.0352 | 0.8173 | 0.5278 | 19.4565 | 32.7408 | 0.4060 |
| Our Zo-1 reimplementation | 5000 | 0.0018 | 0.6180 | 0.6651 | 37.6786 | — | 0.9919 |

Baseline verification: our `control`, `mean_shift_prompt_prior`, and `train_mean` adapted-scorer metrics reproduce the CellGemma baseline JSON values exactly (within 1e-9 in the harness check), confirming identical data, DEG lists, synthetic-cell protocol, and metric definitions.

## Comparison with Zo-1 paper published values (top-100 DEG, 3-seed mean)

Published numbers are from arXiv:2612.04139v2 Table 9 (mean over seeds 1–3; not seed-1-only). Our values are seed 1 only. The paper notes its two arms were scored by a port of the scPerturBench scorer; Zo-1's `mm` decoder matches condition means exactly, whereas the benchmark's baseline generation adds Gaussian sampling noise. Here we show both adapted and mean-matched scorers for all methods for transparency.

| Method / source | Scorer | Pearson Δ (top-100) | MSE (top-100) |
| --- | --- | --- | --- |
| Zo-1 (paper, seeds 1–3) | published port | 0.696 | 0.0380 |
| Train mean (paper, seeds 1–3) | published port | 0.573 | 0.0502 |
| Zo-1 reimpl (ours, seed 1) | adapted | 0.8173 | 0.0352 |
| Zo-1 reimpl (ours, seed 1) | mean-matched | 0.8301 | 0.0348 |
| Train mean (ours, seed 1) | adapted | 0.6968 | 0.0794 |
| Train mean (ours, seed 1) | mean-matched | 0.7364 | 0.0787 |

Interpretation caveat: seed 1 is not directly comparable to the paper's three-seed average (seed-1 Adamson test perturbations are easier for all methods: frozen-split train-mean Pearson Δ is ~0.70 on seed 1 vs 0.575 in the paper's 3-seed mean). The reimplementation matches the paper's method equations and shows the same ordering and large gain over train mean, but it is not the official gated implementation.

## Per-perturbation results (Zo-1 reimplementation, adapted scorer, top-100 DEG)

| Perturbation | MSE | Pearson Δ | E-distance | symKL log2 | Wasserstein | Common-DEG overlap |
| --- | --- | --- | --- | --- | --- | --- |
| ASCC3 | 0.0960 | 0.2309 | 1.4366 | 0.7043 | 38.0836 | 0.2100 |
| CHERP | 0.0428 | 0.7015 | 0.7109 | 0.6740 | 31.6326 | 0.2400 |
| COPB1 | 0.0065 | 0.9150 | 0.1823 | 42.3839 | 18.9581 | 0.3600 |
| DDOST | 0.0076 | 0.9178 | 0.1662 | 41.4167 | 20.2045 | 0.4300 |
| DERL2 | 0.0073 | 0.7718 | 0.1093 | 39.3487 | 39.4118 | 0.3400 |
| DHDDS | 0.1281 | 0.9021 | 1.6068 | 0.6237 | 52.4911 | 0.6400 |
| EIF2B3 | 0.0099 | 0.9917 | 0.1934 | 0.3016 | 39.9122 | 0.7600 |
| EIF2S1 | 0.0710 | 0.9662 | 1.0222 | 0.8064 | 51.9224 | 0.6000 |
| FARSB | 0.0720 | 0.9007 | 0.9931 | 0.4626 | 43.1177 | 0.4900 |
| HSD17B12 | 0.0364 | 0.6775 | 0.5027 | 40.1255 | 39.1477 | 0.2900 |
| P4HB | 0.0045 | 0.7119 | 0.1181 | 41.2407 | 13.0342 | 0.1200 |
| SEL1L | 0.0117 | 0.8445 | 0.3075 | 42.2623 | 8.6114 | 0.2100 |
| TIMM44 | 0.0088 | 0.9863 | 0.1515 | 0.2048 | 39.7236 | 0.6800 |
| TMED2 | 0.0048 | 0.8889 | 0.1083 | 41.1475 | 17.5682 | 0.3300 |
| YIPF5 | 0.0207 | 0.8523 | 0.3077 | 0.1440 | 37.2923 | 0.3900 |

Per-perturbation rows for all methods/cell modes/degs are in `reports/zo1_adamson_seed1_per_condition.csv`; aggregates are in `reports/zo1_adamson_seed1_summary.csv`.

## Leakage controls, deviations, and caveats

- Official Zo-1 code/weights (`zolabs/zo1`) are gated and could not be downloaded anonymously (HTTP 401 for all `code/` and `weights/` files); no HF token exists in this environment. The GitHub repo has no code. See `docs/zo1-research.md`.
- Our implementation uses the closed-form mean head only (ridge λ=1 in rank-128 basis, STRING v12 experimental/database kernel, target-gene median knockdown ratio). The official neural flow head and mean-matched `mm` count decoder are not reproduced; cell distributions here are Gaussian approximations with control std under the adapted scorer contract.
- In the adapted scorer, `imputed` cells are random Gaussian draws without mean matching (matching CellGemma's harness). Because Zo-1 predictions can be sharp with small effect sizes, that synthetic sampling noise lowers mean-based metrics relative to mean-matched/pseudo-bulk scoring; we report both.
- DEG lists are evaluated from public benchmark cells using the CellGemma vectorized Welch t-test against control (evaluation-only), not scanpy's rank_genes_groups; top-5000 Common-DEGs is near-saturated on ~5k panels.
- E-distance caps at 2000 cells (DEG=100) / 150 cells (DEG=5000); Wasserstein is adapted entropic Sinkhorn on ≤300 cells, not upstream OTT bit-parity.
- Adamson is outside CellGemma's 10 named fine-tuning corpora, but K562 is a cell context seen in CellGemma training; interpret as held-out-perturbation/assay evaluation rather than fully unseen-context generalization.

## Artifacts and exact commands

- Code: `benchmarks/zo1bench/`; frozen split: `splits/adamson_seed1.json` (SHA-256 `5924b3c7dbd22f8612bfd46d3ffe9fb1bda85b6086f01900827ac6d41cfc2d35`).
- Reports: `reports/zo1_adamson_seed1_metrics.json`, `reports/zo1_adamson_seed1_summary.csv`, `reports/zo1_adamson_seed1_per_condition.csv`.
- Result contract h5ad: `/home/bioarmbox/stuff/zo1-benchmarks/artifacts/adamson_seed1/result_zo1_reimpl.h5ad` with shape 27291 × 5043, Expcategory counts {'control': 7629, 'stimulated': 9831, 'imputed': 9831}, perturbation counts by category {'control': 1, 'stimulated': 15, 'imputed': 15} (mean-matched imputed cells).
- Gitignored artifacts: `artifacts/datasets/`, `artifacts/gears_cache/`, `artifacts/string/`, `artifacts/<split_id>/`.

```bash
uv sync
uv run python -m benchmarks.zo1bench.prepare
uv run python -m benchmarks.zo1bench.evaluate --dataset adamson --write-result-h5ad
uv run python -m benchmarks.zo1bench.report --dataset adamson
uv run ruff check
uv run ty check
uv run pytest
```

