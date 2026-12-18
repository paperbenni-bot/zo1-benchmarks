# Zo-1 OpenProblems assessment

**Date:** 2026-12-18  
**Decision:** **NO-GO / not run**; prioritize the three genetic scPerturBench slices.
Details and data facts are in [`../docs/zo1-research.md`](../docs/zo1-research.md) §7.

Summary:

- `de_train.h5ad`: 402 × 5,317; 298 train / 96 public_test / 8 control rows; 140
  compounds; cell types B/Myeloid/NK/T; public_test contains B cells (49) and Myeloid
  cells (47) only; all 96 public_test compounds appear in train in other cell types,
  but no `(compound, cell_type)` pair appears in train; target
  `clipped_sign_log10_pval` is a dense signed significance score, not expression.
- Zo-1 predicts log1p expression changes (with chemical transport needing donor-context
  compound responses plus target control cells and a hurdle detection-rate operator);
  it has no native `clipped_sign_log10_pval` head. Mapping predicted expression to the
  significance target or to the CellGemma sparse 32-up/32-down token budget would invent
  a new unvalidated calibration/decoder and repeat the prior target/assay mismatch.
- The pre-registered `cellgemma-openproblems` sparse benchmark already found NO-GO for
  CellGemma (constrained P@64 0.0929 vs combined train-only prior 0.4043; `is_de`
  residual sign 0.4708 vs 0.9442). No comparable Zo-1 contract exists without changing
  the benchmark definition.
- Therefore no OpenProblems numbers are reported. If revisited, a separate pilot would
  need to define a pre-registered expression-to-significance mapping on train-only
  rows and show that Pseudobulk/cell-type compound matching is well-defined; this is
  outside the current same-panel scPerturBench comparison.
