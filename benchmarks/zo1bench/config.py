"""Paths, dataset specs, and constants for the Zo-1 benchmark harness."""

from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
ARTIFACTS_DIR = Path(os.environ.get("ZO1_ARTIFACTS", REPO_ROOT / "artifacts"))
DATASETS_DIR = Path(os.environ.get("ZO1_DATASETS", ARTIFACTS_DIR / "datasets"))
STRING_DIR = Path(os.environ.get("ZO1_STRING_DIR", ARTIFACTS_DIR / "string"))
GEARS_CACHE_DIR = Path(os.environ.get("ZO1_GEARS_CACHE", ARTIFACTS_DIR / "gears_cache"))
SPLITS_DIR = REPO_ROOT / "splits"
REPORTS_DIR = REPO_ROOT / "reports"

# Upstream artifacts and pinned references.
SCPERTURBENCH_COMMIT = "63fd9b95071b894c4f39c8f7eb2bd42ca9a70a77"
GEARS_GENE2GO_URL = "https://dataverse.harvard.edu/api/access/datafile/6153417"
GEARS_ESSENTIAL_PERT_GENES_URL = "https://dataverse.harvard.edu/api/access/datafile/6934320"
STRING_INFO_URL = (
    "https://stringdb-downloads.org/download/protein.info.v12.0/"
    "9606.protein.info.v12.0.txt.gz"
)
STRING_LINKS_URL = (
    "https://stringdb-downloads.org/download/protein.links.detailed.v12.0/"
    "9606.protein.links.detailed.v12.0.txt.gz"
)

# Zo-1 closed-form unseen-perturbation settings from arXiv:2612.04139v2 §4.2.
ZO1_RIDGE_LAMBDA = 1.0
ZO1_RANK = 128
ZO1_STRING_TOP_K = 32
ZO1_STRING_CONFIDENCE = 0.7
ZO1_STRING_CHANNELS = ("experimental", "database")
ZO1_KERNEL_COMBINE = "prob"
ZO1_FEATURE_MODE = "x_plus_kernel_row"
ZO1_APPLY_KNOCKDOWN_RATIO = True


@dataclass(frozen=True)
class DatasetSpec:
    key: str
    display_name: str
    split_id: str
    h5ad_filename: str
    gz_url: str | None
    modality: str
    modality_caveat: str
    extra_caveats: tuple[str, ...] = ()

    @property
    def split_path(self) -> Path:
        return SPLITS_DIR / f"{self.split_id}.json"

    @property
    def h5ad_path(self) -> Path:
        return DATASETS_DIR / self.h5ad_filename


ADAMSON = DatasetSpec(
    key="adamson",
    display_name="Adamson",
    split_id="adamson_seed1",
    h5ad_filename="Adamson.h5ad",
    gz_url="https://ndownloader.figshare.com/files/51510131",
    modality="CRISPRi knockdown",
    modality_caveat=(
        "Adamson is CRISPRi Perturb-seq in K562 cells; Zo-1's unseen-perturbation "
        "arm uses the STRING v12 kernel and the CRISPRi target-gene knockdown rule."
    ),
    extra_caveats=(
        "Adamson is outside CellGemma's 10 named fine-tuning corpora, but K562 is a "
        "cell context seen in CellGemma training; interpret as held-out-perturbation/"
        "assay evaluation rather than fully unseen-context generalization.",
    ),
)

PAPALEXI = DatasetSpec(
    key="papalexi",
    display_name="Papalexi",
    split_id="papalexi_seed1",
    h5ad_filename="Papalexi.h5ad",
    gz_url="https://ndownloader.figshare.com/files/51510116",
    modality="CRISPR knockout",
    modality_caveat=(
        "Papalexi 2021 is an ECCITE-seq CRISPR knockout screen in THP-1 cells. Zo-1's "
        "unseen-perturbation closed-form arm is modality-agnostic at the mean level; "
        "we apply the same STRING kernel and report the target-gene ratio-rule ablation."
    ),
)

FRANGIEH = DatasetSpec(
    key="frangieh",
    display_name="Frangieh",
    split_id="frangieh_seed1",
    h5ad_filename="Frangieh.h5ad",
    gz_url="https://ndownloader.figshare.com/files/51510113",
    modality="CRISPR knockout",
    modality_caveat=(
        "Frangieh 2021 is a Perturb-CITE-seq CRISPR knockout screen in patient-derived "
        "melanoma cells. Cells from Control, IFNγ, and Co-culture contexts are pooled "
        "as in the scPerturBench perturbation-genetic scripts (benchmark-inherited caveat)."
    ),
    extra_caveats=(
        "Frangieh's raw h5ad has three treatment contexts (Control, IFNγ, Co-culture) "
        "for each perturbation. Following scPerturBench and the frozen CellGemma split, "
        "control pseudobulk pools all control cells and each perturbation's mean pools "
        "cells across all three contexts; no treatment covariate is supplied to Zo-1.",
    ),
)

DATASETS: dict[str, DatasetSpec] = {
    ADAMSON.key: ADAMSON,
    PAPALEXI.key: PAPALEXI,
    FRANGIEH.key: FRANGIEH,
}


def get_dataset_spec(key: str) -> DatasetSpec:
    if key not in DATASETS:
        raise KeyError(f"unknown dataset key {key!r}; choose from {sorted(DATASETS)}")
    return DATASETS[key]
