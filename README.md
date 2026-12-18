# zo1-benchmarks

Leakage-aware evaluation of the **Zo-1** closed-form unseen-perturbation mean head on
the same scPerturBench genetic single-gene seed-1 slices used for CellGemma.

## Status (2026-12-18)

- **Research:** [`docs/zo1-research.md`](docs/zo1-research.md) — paper/code/weights
  survey, exact licenses and access status, method, install/inference API, benchmark
  adaptation, leakage rules, caveats, and OpenProblems assessment.
- **Official code/weights blocker:** `zolabs/zo1` on Hugging Face is gated (manual
  access form; unauthenticated URLs return HTTP 401); `Zo-Labs/zo-1` on GitHub
  contains only docs/paper/LICENSE. We therefore ran an independent **from-paper
  reimplementation** of the closed-form mean head, fitted fresh on each frozen
  benchmark train split. No official weights or shipped decoders are used.
- **Completed slices (seed 1):**
  - Adamson: [`reports/zo1_adamson_seed1.md`](reports/zo1_adamson_seed1.md)
  - Papalexi: [`reports/zo1_papalexi_seed1.md`](reports/zo1_papalexi_seed1.md)
  - Frangieh: [`reports/zo1_frangieh_seed1.md`](reports/zo1_frangieh_seed1.md)
- **OpenProblems:** assessed and documented as NO-GO:
  [`reports/zo1_openproblems_assessment.md`](reports/zo1_openproblems_assessment.md).

Each slice reports the adapted CellGemma scPerturBench scorer (MSE, Pearson Δ,
E-distance, symmetric KL, Wasserstein, Common-DEGs@100/5000) for control/no-change,
train-only mean-shift prompt prior, train mean, and the Zo-1 reimplementation, plus a
mean-matched Gaussian scorer variant (pseudo-bulk-consistent and closer to Zo-1's
mean-matched `mm` decoder). Baseline metrics reproduce CellGemma's reported values
exactly on Adamson and Papalexi.

## Reproduce

```bash
uv sync
uv run python -m benchmarks.zo1bench.prepare
uv run python -m benchmarks.zo1bench.evaluate --dataset adamson --write-result-h5ad
uv run python -m benchmarks.zo1bench.evaluate --dataset papalexi --write-result-h5ad
uv run python -m benchmarks.zo1bench.evaluate --dataset frangieh --write-result-h5ad
uv run python -m benchmarks.zo1bench.report --dataset adamson
uv run python -m benchmarks.zo1bench.report --dataset papalexi
uv run python -m benchmarks.zo1bench.report --dataset frangieh
uv run ruff check
uv run ty check
uv run pytest
```

## Layout

```
benchmarks/zo1bench/
  config.py      paths, dataset specs, Zo-1 hyperparameters
  data.py        streaming h5ad sufficient statistics and data download helpers
  splits.py      frozen split loading/hash verification + GEARS split reproduction
  kernel.py      STRING v12 experimental/database kernel (top-32, threshold 0.7)
  method.py      closed-form Zo-1 unseen-perturbation mean head
  metrics.py     adapted scPerturBench/pertpy metrics (ported from CellGemma harness)
  evaluate.py    train-only fit, baselines, dual Gaussian scorer, reports, result h5ad
  report.py      Markdown report writer
  prepare.py     data/cache verification and downloads
docs/            research summary and adaptation/leakage notes
reports/         per-slice Markdown/JSON/CSV results + CellGemma reference values
splits/          frozen seed-1 split manifests copied from cellgemma-benchmarks
tests/           unit tests (no network/large data required)
artifacts/       gitignored large data, STRING cache, and result h5ad files
```
