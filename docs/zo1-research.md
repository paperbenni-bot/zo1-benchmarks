# Zo-1 research summary and benchmark adaptation notes

**Date:** 2026-12-18  
**Scope:** Research notes for an independent, leakage-aware Zo-1 evaluation on the same
scPerturBench seed-1 slices used for CellGemma. All upstream links were accessed on
2026-12-18.

## 1. Paper and releases

- **Paper:** Danai Brilli and Maria Georgila, *“Retrieval, not pretraining: Zo-1 sets the
  state of the art in single-cell perturbation prediction”*, arXiv:2612.04139 (v1
  2026-12-02; v2 2026-12-04), Zo Labs. arXiv license CC-BY-4.0.
- **Project page:** <https://zo-labs.github.io/zo-1/> — contains the preprint PDF,
  architecture figure, results, and links to code/weights.
- **GitHub:** <https://github.com/Zo-Labs/zo-1> (pinned HEAD `176611f` on 2026-12-18).
  The repository contains only `LICENSE` (Apache-2.0), a 6-byte `README.md`, and
  `docs/` (`index.html`, `assets/zo1-preprint.pdf`, `assets/fig_architecture.png`).
  **There is no model or training code in the GitHub repository.**
- **Hugging Face:** <https://huggingface.co/zolabs/zo1> (alias
  <https://huggingface.co/dbrilli/zo1> redirects with HTTP 307 to `zolabs/zo1`).
  - **License:** Apache-2.0 (model card tag and `LICENSE`).
  - **Access:** gated (`gated: auto` in the Hub API, with a card form headed
    “Request access to zo1” stating that access is reviewed manually). All
    `code/*` and `weights/*` URLs return HTTP 401 without an accepted request/token.
    This environment has no Hugging Face token and we did not create an account or
    bypass the gate.
  - **Public files:** the model card/README is public and lists 91 files total under
    `code/` and `weights/` (file sizes from the public Hub tree API):
    - `code/infer.py`, `code/train.py`, `code/requirements.txt`, and `code/zo1/`
      (`__init__.py`, `build.py`, `export.py`, `inference.py`, `model.py`,
      `objects.py`, `operator.py`, `paths.py`, `prep.py`) plus
      `code/zo1/benchmarks/{systema,tahoe}/...` and four split JSON files.
    - `weights/replogle_nadig/{k562,rpe1,jurkat,hepg2}/`: `config.json`,
      `context.safetensors` (~54–55 MB), `flow_head.safetensors` (82 MB),
      `operator.safetensors` (~55–57 MB).
    - `weights/systema/{adamson,rpe1,k562,norman}/`: `config.json` and
      `operator.safetensors` (207, 276, 296, 209 MB respectively).
    - `weights/tahoe/{C32,HOP62,HepG2_C3A,Hs_766T,PANC-1}/`: `config.json` +
      `operator.safetensors` (~16 MB each), plus `donor_table.json` (3.2 MB) and
      `donor_table.safetensors` (455 MB), `summary.json`.
- **Demo Space:** <https://huggingface.co/spaces/danaibrilli/zo1-demo> (public,
  Apache-2.0; files `app.py`, `mcp_tools.py`, `zo1_infer.py`, `requirements.txt`).
  Its `README.md` states `HF_TOKEN` is required because `zolabs/zo1` is gated; at
  inspection its public `/config` still rendered the “HF_TOKEN secret is not set” warning.
  The Space source is still useful because `zo1_infer.py` exposes the exact exported
  NumPy inference formulas (see §3).
- **Upstream data licenses cited by the model card:**
  Replogle et al. 2022 K562/RPE1 (CC-BY-4.0), Replogle annotations (CC0), Nadig et al.
  2025 HepG2/Jurkat via GEO GSE264667 (public NCBI GEO), Tahoe-100M (CC0), Adamson 2016
  and Norman 2019 GEARS releases (public Harvard Dataverse), STRING v12 human network
  (CC-BY-4.0).

## 2. Install, weights, and inference API from the published artifacts

Because `code/` and `weights/` are gated, the exact `requirements.txt` contents and
source strings could not be read. The public model card and Space reveal the following:

- **Install (model card):** `pip install -r code/requirements.txt`. The demo Space's
  standalone wrapper only needs `numpy>=2.0`, `safetensors>=0.4`, `pandas`; the model
  card says mean-only predictions need only NumPy and seconds on CPU, while cell
  predictions need torch (the optional 20M-parameter flow head).
- **CLI (model card):**
  ```bash
  python code/infer.py mean --model weights/replogle_nadig/hepg2 --perts ABCB7 GAR1 --out means.npz
  python code/infer.py cells --model weights/replogle_nadig/hepg2 --perts ABCB7 \
      --controls my_hepg2_controls.npy --n_cells 200 --out cells.npz
  python code/infer.py tahoe --model weights/tahoe/PANC-1 \
      --perts "[('Bortezomib', 0.05, 'uM')]" --out drug.npz
  python code/infer.py systema --model weights/systema/rpe1 --perts POLR2A --out gene.npz
  ```
- **Retraining (model card):** `python code/train.py all --raw_dir RAW --work WORK
  --out my_weights/` runs `build` (h5ad → normalized matrix, 2,000 HVGs), `split`,
  `fit` (one GPU, ~10 min/line), `export`; `train.py --help` documents new-dataset input.
  Tahoe/Systema training code lives under `code/zo1/benchmarks/`.
- **Input/output contract:** each model has a fixed gene order in `config.json["genes"]`;
  Replogle-Nadig uses `log1p(counts per 10,000)`, Tahoe uses `log1p(raw counts)` on
  Tahoe's 2,000 variable genes, and Systema uses the benchmark's own processing
  (`config.json["expression_space"]`). Every command writes an `.npz` with predictions
  and gene names.
- **Exported Systema inference (from public Space `zo1_infer.py`, mirroring
  `code/zo1/inference.py`):**
  - loaded tensors include `ctrl`, `ybar`, `xm`, `B`, `V`, `gene_feature_single`,
    `gene_weight_single` (and pair variants `gene_feature`, `gene_weight`);
  - for a single target gene `t`: `F = concat(gene_feature_single[t], gene_weight_single[t])`,
    then `mu = ybar + ((F - xm) @ B) @ V.T`; for gene pairs, features/weights are
    averaged over the two target genes;
  - if `config["config"]["kd_mode"] == "ratio"`, the perturbed gene's own predicted
    expression is overwritten as `mu[t] = knockdown_rho * ctrl[t]` (otherwise
    `max(ctrl[t] + rho, 0)`); the demo returns `delta = mu - ctrl`;
  - the model is Numpy-only and CPU-only in this arm.

## 3. Method as described in the paper

Zo-1 is a closed-form retrieval-rescaling model with no pretraining corpus. For a target
context `c` and perturbation `p`, responses are condition-mean log1p shifts
`δ(c,p) = mean_log1p(c,p) - mean_log1p(control_c)` over `G = 2,000` genes (or the
Systema dataset's own 5,045–6,017-gene list).

- **Kernel:** `w_i = K(p, p_i)` weights measured responses of related perturbations;
  `x = Σ_i w_i δ(c_i, p_i)`.
- **Operator:** `μ = A(φ_c) x + b(φ_c)`. For genetic transport, both training X/Y are
  column-centred; stage 1 fits per-gene diagonal rescale `d` by ridge with penalty
  `μ=0.1`; stage 2 fits residual `R = Y_c - X_c ⊙ d` with `λ=10` and truncates to rank
  `r=128` (`A = diag(d) + Π_r(W*)`), ~0.518M parameters, fitted in ~6 s on CPU at
  `G=2,000`.
- **Unseen-perturbation arm (the task relevant to scPerturBench):**
  - Genetic kernel `K(p,q)` is a **STRING v12** edge weight between perturbed genes,
    restricted to the **experimental and database** channels at confidence ≥ 0.7 and
    truncated to the **top m=32 neighbours**. Text-mining and co-expression channels are
    deliberately excluded because they post-date/partly derive from the Perturb-seq
    atlases being evaluated.
  - Axis C (donor contexts) is empty; Axis P is the kernel-weighted mean response of
    *other* perturbations in the target context, plus `log1p` of total kernel mass as a
    confidence scalar.
  - There is no identity term and no donor context. The operator is replaced by a
    **single ridge at λ=1 in the rank-128 basis of the fitting responses** (no per-gene
    rescaling).
  - **CRISPRi target-gene term:** the perturbed gene's own predicted level is set to its
    control level times the median knockdown ratio over fitting perturbations. The paper
    describes this term as CRISPRi-specific and used only in the unseen-perturbation arm.
- **Flow and decoder:** an optimal-transport conditional flow in a 64-dimensional program
  latent supplies per-cell shape; samples are recentred so mean contribution is exactly
  zero (mean metrics measure the operator alone). The `mm` decoder applies geometric
  shrinkage `g=0.2`, multiplies by per-cell response, then rescales per condition/gene
  so realised means equal `μ` exactly. Chemical perturbations switch to a hurdle decoder
  and identity/correlation-weighted transport; zero-shot contexts collapse the operator
  to a parameter-free diagonal control-profile law. A reliability head orders queries.

## 4. Published benchmark values relevant to these slices

- **scPerturBench unseen single perturbations, top-100 DEG genes, mean over seeds 1–3**
  (paper Tables 9 and 12–16; published competitor rows from scPerturBench, our read of
  paper):
  - Adamson: Zo-1 Pearson Δ 0.696, MSE 0.0380, E-distance 0.809, symKL 26.56,
    Wasserstein 28.3; train mean 0.573 / 0.0502 / 0.756 / 25.95 / 36.9.
  - Frangieh: Zo-1 0.589 / 0.0074 / 0.162 / 41.61 / 32.8; train mean
    0.363 / 0.0098 / 0.212 / 41.32 / 34.7.
  - Papalexi: Zo-1 0.539 / 0.0596 / 0.842 / 36.44 / 29.2; train mean
    0.219 / 0.0616 / 0.805 / 36.40 / 35.8.
  The paper notes that its Zo-1 arms and baselines were scored through a port of the
  scPerturBench/pertpy scorer and that mean-level metrics do not see the flow.
- **Systema validation** (model card, split seed 1, trained on GEARS training
  perturbations): Adamson 5,060 genes / 6 validation perturbations — Pearson Δ vs
  control 0.847, vs average perturbation 0.402; RPE1 0.601/0.410; K562 0.448/0.335;
  Norman 0.579/0.522. (The model card/paper report validation scores for released
  Systema weights rather than benchmark test scores.)

## 5. Access blocker and what we ran instead

**Blocker:** official Zo-1 `code/` and weights are gated on Hugging Face; direct requests
to `https://huggingface.co/zolabs/zo1/resolve/main/...` return HTTP 401, and the GitHub
repo contains no code. No HF token is available in this environment. The demo Space can
list its API schema but its own configuration reports `HF_TOKEN` is unset, so it cannot
serve predictions either. We did not bypass the gate.

**What ran:** an independent from-paper reimplementation of the unseen-perturbation
closed-form mean head, fitted fresh on each benchmark's train-only data:

1. Build STRING v12 kernel from public `protein.links.detailed.v12.0` +
   `protein.info.v12.0` for the benchmark panel genes: `prob = 1 - (1-e)(1-d)` from the
   experimental/database channel scores, threshold ≥ 0.7, top-32 neighbours per gene
   (row-truncated, directed), diagonal zeroed. Missing panel symbols have zero rows.
2. For training perturbations, compute measured deltas `δ_q = mean(q) - mean(control)` from
   the benchmark h5ad. Form features `F(p) = [Σ_q K(p,q) δ_q, K(p,:)]`, matching the two
   concatenated gene feature/weight blocks in the Space wrapper and paper Eq. 3/Axis P.
3. Fit dual ridge at λ=1 on column-centred training responses `Y_c` in the rank-
   `min(128, n_train)` SVD basis of `Y_c`; compute `ybar` from train expression means.
4. Predict `μ(p) = ybar + ridge(F(p)-mean(F_train)) Vᵀ`; set target gene's expression to
   `rho * ctrl[target]` where `rho` is the median train-split target/control expression
   ratio. Convert to delta vs control for scoring.
5. Score with the CellGemma-adapted scPerturBench scorer on the same 5k-gene panels and
   frozen splits, using both:
   - `adapted_gaussian`: CellGemma harness protocol (Gaussian synthetic cells around
     predicted mean with control std, no mean matching), allowing direct comparison to
     CellGemma reported values;
   - `mean_matched_gaussian`: synthetic Gaussian cells recentred so their sample mean
     equals the predicted condition mean exactly, mimicking Zo-1's `mm` mean-matched
     decoder and removing synthetic sampling noise.

## 6. Benchmark slices, split and leakage rules

- Frozen manifests copied read-only from `cellgemma-benchmarks/splits/`:
  - `adamson_seed1.json`: train/val/test 52/6/15, split SHA-256
    `5924b3c7dbd22f8612bfd46d3ffe9fb1bda85b6086f01900827ac6d41cfc2d35`;
    panel 5,043 genes; CRISPRi K562.
  - `papalexi_seed1.json`: 14/2/5, SHA-256
    `7ac139705369cfae4956644aa2d7d3759626cef0cd8ff4edc66bdd1813c77006`;
    panel 5,013 genes; CRISPR knockout THP-1 (modality mismatch caveat vs CRISPRi rule).
  - `frangieh_seed1.json`: 109/13/31, SHA-256
    `cdc76cdb0f59957afcd3f098f751e56c166daae6221dca83e0431295ac1d8151`;
    panel 5,124 genes; CRISPR knockout patient-derived melanoma. Control, IFNγ and
    Co-culture cells are pooled exactly as in scPerturBench/CellGemma frozen split;
    no treatment covariate is available to Zo-1 (benchmark-inherited caveat).
- Train/test/val partitions are disjoint; all 73/21/153 allowed target genes appear in
  each panel. Test perturbations are never in the attribute library, feature mean,
  SVD basis, ridge fit, or knockdown-ratio calculation; test responses are loaded only
  for evaluation. Baselines are control/no-change, prompt-prior mean-shift
  (`max(0, ctrl + mean(train deltas))`), and equal-weight train mean expression.
- **Panel adaptation:** official Zo-1 uses a fixed 2,000-gene space for Replogle/Tahoe
  and 5,045–6,017 dataset genes for Systema. To compare on the same scPerturBench
  5k-gene panels as CellGemma, we fit the closed-form operator on each benchmark's own
  5,043/5,013/5,124-gene panel and its STRING graph. This is a deliberate same-panel
  adaptation, not execution of the released weights.
- **Deviations from official Zo-1:** (a) reimplementation from paper/wrapper, not gated
  official code; (b) closed-form mean head only — no 20M flow head or official `mm`
  count decoder; cell distributions are Gaussian approximations; (c) Gaussian synthetic
  cells vs official count decoding; we report both adapted and mean-matched scorers;
  (d) DEG lists use vectorized Welch t-test (CellGemma port) instead of scanpy
  `rank_genes_groups`; (e) E-distance/Wasserstein use documented caps/adapted Sinkhorn;
  (f) target-gene median ratio rule applied to all three slices, with Papalexi/Frangieh
  knockout modality caveat (Space wrapper config supports a per-dataset `kd_mode`).
- **Implementation diagnostics:** baseline metrics from our port reproduce CellGemma's
  reported `control`, `mean_shift_prompt_prior` and `train_mean` JSON values exactly
  (within `1e-9`) on Adamson and Papalexi, verifying data identity, DEG lists,
  synthetic-cell RNG, and metric formulas. Validation-only kernel/feature sweeps (seeds
  1–3 validation perturbations; no test labels) showed that alternative interpretations
  gave similar results on these small STRING subgraphs (top-100 pseudo-bulk Pearson Δ
  ranges across `prob`/`max`/clipped-sum, directed/symmetric top-32, and feature
  variants: Adamson 0.34–0.733, Frangieh 0.43–0.645, Papalexi 0.34–0.497), so we fixed
  the paper's literal settings (`prob`, directed top-32, raw `x + kernel-row`) without
  tuning on test. A post-hoc seed-2/3 Adamson diagnostic gave three-seed adapted-scorer
  Pearson Δ ≈0.668 and MSE ≈0.0369 for our reimplementation, close to the paper's
  0.696/0.0380 given scorer/port differences.

## 7. OpenProblems assessment (brief)

**Data inspected (read-only):** `/home/bioarmbox/stuff/cellgemma-openproblems` and
`/home/bioarmbox/stuff/openproblems-data/de_train.h5ad` (402 × 5,317; 298 train / 96
public_test / 8 control rows; 140 compounds; cell types T/NK/B/Myeloid; public_test
rows only B cells 49 and Myeloid 47; every public_test compound occurs in train in
other cell types, but no `(compound, cell_type)` pair occurs in train). The target is
`clipped_sign_log10_pval` ∈ [−4, 4] (non-zero dense significance; train logFC sign
agrees with significance sign on all non-control rows); pseudobulk and 298k single-cell
PBMC count matrices exist separately (147 compounds, 3 doses, 4 cell types).

**Decision: not run.**
- **Target mismatch:** Zo-1 predicts log1p expression changes (and, for chemical
  transport, detection-rate changes through its hurdle decoder), not dense signed
  log10 p-values. It has no significance head; mapping its expression prediction to
  `clipped_sign_log10_pval` or to the sparse `is_de` residual benchmark would require
  inventing an unvalidated calibration/decoder and would repeat the CellGemma
  OpenProblems target/assay mismatch that already produced a negative result.
- **Task mismatch:** OpenProblems is chemical PBMC treatment data; Zo-1's unseen-gene
  STRING kernel does not apply (drugs have no STRING gene identity), and the chemical
  arm is a donor-context transport operator requiring matched compound responses and
  target-context control cells plus detection-rate/expression operators. While PKIS-
  style chemical transport is conceptually closer than the gene kernel, fitting and
  calibrating a new significance target is not a faithful, straightforward Zo-1
  evaluation and would not be comparable to the CellGemma numbers.
- **Derived sparse benchmark:** the pre-registered CellGemma OpenProblems benchmark is
  defined for sparse `+GENE/-GENE` Stage-1 calls with a fixed 32-up/32-down budget;
  Zo-1's dense mean head has no native sparse call budget or abstention interface.
  Reusing it would require a new top-k magnitude mapping and would mix two different
  model contracts. We therefore prioritize the three genetic scPerturBench slices and
  document this NO-GO rather than fabricate an incompatible score.

## 8. Exact reproduction commands and artifacts

```bash
uv sync
uv run python -m benchmarks.zo1bench.prepare  # verifies/downloads h5ad, GEARS cache, STRING v12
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

Large data/weights/caches stay under gitignored `artifacts/`:
`artifacts/datasets/{Adamson,Papalexi,Frangieh}.h5ad`,
`artifacts/gears_cache/`, `artifacts/string/`, and
`artifacts/<split_id>/result_zo1_reimpl.h5ad`. Reports are committed under `reports/`.
The upstream research copies live under `/home/bioarmbox/stuff/zo-1-upstream`,
`/home/bioarmbox/stuff/zo-1-space`, and `/home/bioarmbox/stuff/zo1-data` (outside the
public repo).
