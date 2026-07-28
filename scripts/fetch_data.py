#!/usr/bin/env python3
"""Fetch the official CC BY supplementary workbook without committing it."""

from __future__ import annotations

import argparse
import io
import urllib.request
import zipfile
from pathlib import Path

from longevity_transfer.io import file_sha256


URL = (
    "https://www.ebi.ac.uk/europepmc/webservices/rest/"
    "PMC12073903/supplementaryFiles?includeInlineImage=false"
)
FILENAME = "ACEL-24-e14465-s003.xlsx"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", default="data/raw")
    args = parser.parse_args()
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    destination = output_dir / FILENAME
    with urllib.request.urlopen(URL, timeout=120) as response:
        archive = response.read()
    with zipfile.ZipFile(io.BytesIO(archive)) as zipped:
        with zipped.open(FILENAME) as source, destination.open("wb") as target:
            while chunk := source.read(1024 * 1024):
                target.write(chunk)
    print(f"{destination}\tsha256={file_sha256(destination)}")


if __name__ == "__main__":
    main()

