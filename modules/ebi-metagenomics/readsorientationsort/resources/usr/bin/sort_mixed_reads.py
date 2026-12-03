#!/usr/bin/env python3
"""Sort an already-selected mixed sample; emit FASTQs and reports for Nextflow.

This entry point reuses the tested sorting functions in prepare_mixed_orientation.
Sample-level detection and pass-through belong to the calling workflow.
"""

import argparse
import csv
import logging
import math
import re
import subprocess
import sys
from pathlib import Path

from prepare_mixed_orientation import sort_mixed


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version="1.0.0")
    parser.add_argument("--sample", required=True)
    parser.add_argument("--r1", required=True, type=Path)
    parser.add_argument("--r2", required=True, type=Path)
    parser.add_argument("--cm", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--cpu", type=int, default=0,
                        help="cmsearch workers; 0 runs serially; N workers use N+1 threads")
    parser.add_argument("--z-mb", type=float, default=1000)
    parser.add_argument("--chunk-pairs", type=int, default=100000)
    parser.add_argument("--pair-policy", choices=["both", "either"], default="both")
    args = parser.parse_args()
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", args.sample):
        parser.error("Sample must start with a letter/digit and contain only letters, digits, _, . or -")
    if args.cpu < 0 or args.chunk_pairs < 1 or not math.isfinite(args.z_mb) or args.z_mb <= 0:
        parser.error("--cpu must be nonnegative; --chunk-pairs and --z-mb must be positive and finite")
    for field in ("r1", "r2", "cm"):
        path = getattr(args, field).resolve()
        if not path.is_file():
            parser.error(f"Missing {field} file: {path}")
        setattr(args, field, path)
    if args.r1.samefile(args.r2):
        parser.error("R1 and R2 must be distinct files")
    args.outdir = args.outdir.resolve()
    args.cmsearch_command = "cmsearch"
    return args


def main(args):
    staging = args.outdir.with_name(args.outdir.name + ".partial")
    if args.outdir.exists() or staging.exists():
        raise ValueError("Output or .partial directory already exists")
    staging.mkdir(parents=True)
    counts, forward, reverse = sort_mixed(args, staging)
    summary = {
        "sample": args.sample,
        "pair_policy": args.pair_policy,
        **counts,
        "retained_pct": f"{100 * counts['retained_pairs'] / counts['input_pairs']:.3f}",
        "forward_file": forward.name,
        "reverse_file": reverse.name,
    }
    with (staging / f"{args.sample}.orientation_sort.tsv").open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=summary, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerow(summary)
    (staging / "pair_decisions.tsv.gz").rename(staging / f"{args.sample}.pair_decisions.tsv.gz")
    for table in (staging / "cmsearch").glob("chunk_*.tbl.gz"):
        table.rename(table.with_name(f"{args.sample}.{table.name}"))
    staging.rename(args.outdir)
    logging.info("Sorted %d of %d pairs", counts["retained_pairs"], counts["input_pairs"])


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    try:
        main(parse_args())
    except (OSError, EOFError, ValueError, UnicodeError, subprocess.CalledProcessError) as error:
        logging.error("%s", error)
        sys.exit(1)
