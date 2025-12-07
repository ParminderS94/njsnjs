#!/usr/bin/env python3
"""Download GTEx median gene TPM data and extract Artery - Aorta expression."""

from __future__ import annotations

import argparse
import csv
import gzip
import shutil
import sys
from pathlib import Path
from urllib.parse import urlparse
from urllib.request import urlopen

DEFAULT_URL = (
    "https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/"
    "GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz"
)
DEFAULT_TISSUE = "Artery_Aorta"
DEFAULT_OUTPUT = Path(
    "data/processed/gtex_v10_median_gene_expression_artery_aorta.tsv"
)
DEFAULT_RAW_DIR = Path("data/raw")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Fetch the GTEx median gene expression matrix and extract the "
            "values for a specific tissue."
        )
    )
    parser.add_argument(
        "--url",
        default=DEFAULT_URL,
        help="File to download (default: GTEx v10 median TPM matrix).",
    )
    parser.add_argument(
        "--tissue",
        default=DEFAULT_TISSUE,
        help="Tissue column to extract from the matrix.",
    )
    parser.add_argument(
        "--raw-path",
        type=Path,
        default=None,
        help="Where to store the downloaded GCT file (defaults to data/raw/).",
    )
    parser.add_argument(
        "--output-path",
        type=Path,
        default=DEFAULT_OUTPUT,
        help="Where to write the extracted tissue-level table.",
    )
    parser.add_argument(
        "--force-download",
        action="store_true",
        help="Re-download the raw file even if it already exists.",
    )
    return parser.parse_args()


def resolve_raw_path(url: str, raw_path: Path | None) -> Path:
    if raw_path is not None:
        return raw_path
    filename = Path(urlparse(url).path).name
    if not filename:
        raise SystemExit(f"Could not derive a filename from URL: {url}")
    return DEFAULT_RAW_DIR / filename


def download(url: str, destination: Path, force: bool = False) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists() and not force:
        print(f"✔ Using cached download at {destination}")
        return

    print(f"⬇️  Downloading {url}")
    with urlopen(url) as response, open(destination, "wb") as buffer:
        shutil.copyfileobj(response, buffer)
    print(f"✔ Saved to {destination}")


def extract_tissue(
    gct_path: Path,
    output_path: Path,
    tissue_column: str,
) -> None:
    if not gct_path.exists():
        raise FileNotFoundError(
            f"GCT file {gct_path} is missing. Run with --force-download?"
        )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(gct_path, "rt") as source:
        version = source.readline().strip()
        if not version.startswith("#1."):
            raise ValueError(f"{gct_path} is not a valid GCT file (saw {version}).")

        dimensions = source.readline().strip()
        header = source.readline().rstrip("\n").split("\t")

        try:
            name_idx = header.index("Name")
            desc_idx = header.index("Description")
            tissue_idx = header.index(tissue_column)
        except ValueError as exc:
            raise SystemExit(
                f"Tissue '{tissue_column}' not found in {gct_path.name}."
            ) from exc

        with open(output_path, "w", newline="") as sink:
            writer = csv.writer(sink, delimiter="\t")
            writer.writerow(["Name", "Description", tissue_column])

            for line in source:
                fields = line.rstrip("\n").split("\t")
                writer.writerow(
                    [
                        fields[name_idx],
                        fields[desc_idx],
                        fields[tissue_idx],
                    ]
                )

    print(
        f"✔ Wrote {tissue_column} median expression values for "
        f"{dimensions.split()[0]} genes to {output_path}"
    )


def main() -> None:
    args = parse_args()
    raw_path = resolve_raw_path(args.url, args.raw_path)

    download(args.url, raw_path, force=args.force_download)
    extract_tissue(raw_path, args.output_path, args.tissue)


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        sys.exit("Aborted by user.")
