"""Prepare benchmark data, GEARS cache, and STRING v12 files."""

from __future__ import annotations

import argparse

from .config import STRING_DIR, get_dataset_spec
from .data import ensure_dataset_h5ad, ensure_gears_cache
from .kernel import ensure_string_files


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--dataset", default="all", choices=["all", "adamson", "papalexi", "frangieh"])
    args = parser.parse_args()
    keys = ["adamson", "papalexi", "frangieh"] if args.dataset == "all" else [args.dataset]
    for key in keys:
        spec = get_dataset_spec(key)
        path = ensure_dataset_h5ad(spec)
        print(f"{key}: {path} ({path.stat().st_size} bytes)")
    gene2go, essential = ensure_gears_cache()
    print(f"GEARS cache: {gene2go}, {essential}")
    info, links = ensure_string_files(STRING_DIR)
    print(f"STRING v12 files: {info}, {links}")


if __name__ == "__main__":
    main()
