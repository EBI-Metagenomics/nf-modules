#!/usr/bin/env python3
"""Check whether the forward percentage among R1 reads with accepted hits falls inside the mixed range.

The inputs are the sampled R1 reads in FASTA format and their cmsearch tblout.
Each target name is the original read ID up to the first whitespace.
"""

import argparse
import csv
import logging
import sys
from collections import defaultdict
from collections.abc import Iterable
from fractions import Fraction
from pathlib import Path


def sampled_read_ids(fasta: Path) -> set[str]:
    """Read the unique target names from the FASTA searched by cmsearch."""
    read_ids = set()
    with fasta.open() as reads:
        for header in reads:
            if header.startswith(">"):
                fields = header[1:].split(maxsplit=1)
                if not fields:
                    raise ValueError("Missing read ID in sampled FASTA")
                read_id = fields[0]
                if read_id in read_ids:
                    raise ValueError(f"Duplicate read ID in sampled FASTA: {read_id}")
                read_ids.add(read_id)
    return read_ids


def classify_reads(
    hits: Iterable[str],
    read_ids: set[str],
    min_forward: Fraction,
    max_forward: Fraction,
    min_hit: Fraction,
) -> tuple[int | None, int | None, int, Fraction | None, str]:
    """Require sufficient accepted hits, then classify the forward percentage."""

    best = defaultdict(dict)

    for line in hits:
        line = line.strip()
        if line.startswith("#") or not line:
            continue
        fields = line.split()

        # example cmsearch --tblout row:
        # read3 - 5S_rRNA RF00001 hmm 3 118 3 115 + - 6 0.68 0.1 77.8 1.8e-19 ! -
        # The last field we use is the inclusion flag at index 16. The target description follows it.
        # fields[9] is the strand on which the model matches the read (+ or -).

        if len(fields) < 17 or fields[9] not in ("+", "-"):
            raise ValueError(f"Unexpected cmsearch tblout row: {line.rstrip()}")

        if fields[16] != "!":  # Only included hits count.
            logging.warning(
                "Skipping cmsearch hit for read %s: inclusion flag is %s",
                fields[0],
                fields[16],
            )
            continue

        # fields[0] is the read name, fields[9] is strand, fields[14] is bit score for this hit
        read_id, strand, score = fields[0], fields[9], float(fields[14])
        if read_id not in read_ids:
            raise ValueError(f"Unexpected target ID in cmsearch output: {read_id}")
        scores = best[read_id]
        if strand not in scores or score > scores[strand]:
            scores[strand] = score

    tested_reads_count = len(read_ids)
    hit_reads_count = len(best)
    no_hit_count = tested_reads_count - hit_reads_count

    if tested_reads_count == 0:
        return None, None, no_hit_count, None, "no_hits"

    if 100 * hit_reads_count <= min_hit * tested_reads_count:
        return None, None, no_hit_count, None, "insufficient_hits"

    forward_readscount = reverse_readscount = 0
    for scores in best.values():
        # A missing strand ranks below every reported bit score.
        plus = scores.get("+", float("-inf"))
        minus = scores.get("-", float("-inf"))
        if plus > minus:
            forward_readscount += 1
        elif minus > plus:
            reverse_readscount += 1

    if forward_readscount + reverse_readscount == 0:
        return 0, 0, no_hit_count, None, "no_resolved_hits"

    forward_percent = Fraction(100 * forward_readscount, hit_reads_count)
    mixed = min_forward <= forward_percent <= max_forward
    classification = "mixed" if mixed else "not_mixed"

    return (
        forward_readscount,
        reverse_readscount,
        no_hit_count,
        forward_percent,
        classification,
    )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--sample", required=True, help="Sample ID for the output TSV")
    parser.add_argument(
        "--fasta",
        required=True,
        type=Path,
        help="FASTA of the reads searched by cmsearch, with their original R1 IDs",
    )
    parser.add_argument(
        "--cmsearch-hits-tblout",
        required=True,
        type=Path,
        help="Path to the cmsearch --tblout results file to read",
    )
    parser.add_argument(
        "--cm-database",
        required=True,
        type=Path,
        help="Path to the covariance-model database file used by cmsearch, recorded in the output TSV",
    )
    parser.add_argument(
        "--sampled-reads",
        type=int,
        default=2500,
        help="Number of R1 reads requested (default: 2500)",
    )

    parser.add_argument(
        "--min-forward-pct",
        default="40",
        help="Minimum forward percentage for mixed orientation, inclusive (default: 40)",
    )
    parser.add_argument(
        "--max-forward-pct",
        default="60",
        help="Maximum forward percentage for mixed orientation, inclusive (default: 60)",
    )

    parser.add_argument(
        "--min-hit-pct",
        default="50",
        help=(
            "Continue only when the percentage of tested R1 reads with an accepted Rfam hit exceeds this cutoff (default: 50)."
        ),
    )

    args = parser.parse_args()

    try:
        min_forward = Fraction(args.min_forward_pct)
        max_forward = Fraction(args.max_forward_pct)
    except (ValueError, ZeroDivisionError):
        parser.error(
            "--min-forward-pct and --max-forward-pct must be numeric percentages"
        )

    if not 0 <= min_forward <= max_forward <= 100:
        parser.error(
            "Percentages must satisfy 0 <= min-forward-pct <= max-forward-pct <= 100"
        )

    # validation
    try:
        min_hit = Fraction(args.min_hit_pct)
    except (ValueError, ZeroDivisionError):
        parser.error("--min-hit-pct must be a numeric percentage")

    if not 0 <= min_hit <= 100:
        parser.error("--min-hit-pct must be between 0 and 100")

    if args.sampled_reads < 1:
        parser.error("--sampled-reads must be positive")

    args.min_forward = min_forward
    args.max_forward = max_forward
    args.min_hit = min_hit

    return args


def main() -> None:
    args = parse_args()
    read_ids = sampled_read_ids(args.fasta)

    with args.cmsearch_hits_tblout.open() as hits:
        (
            forward_readscount,
            reverse_readscount,
            no_hit_count,
            forward_percent,
            classification,
        ) = classify_reads(
            hits=hits,
            read_ids=read_ids,
            min_forward=args.min_forward,
            max_forward=args.max_forward,
            min_hit=args.min_hit,
        )

    tested_reads_count = len(read_ids)
    hit_reads_count = tested_reads_count - no_hit_count
    hit_pct_text = ""
    if tested_reads_count:
        hit_pct_text = f"{100 * hit_reads_count / tested_reads_count:.3f}"

    resolved = None
    if forward_readscount is not None and reverse_readscount is not None:
        resolved = forward_readscount + reverse_readscount

    forward_pct_text = ""
    if forward_percent is not None:
        forward_pct_text = f"{float(forward_percent):.3f}"

    report = classification.replace("_", " ")
    if classification == "insufficient_hits":
        classification = "not_mixed"
        report = (
            f"not mixed: insufficient hits "
            f"(≤{args.min_hit_pct}% of tested R1 reads had Rfam hits)"
        )

    row = {
        "sample": args.sample,
        "cm_database": args.cm_database,
        "reads_requested": args.sampled_reads,
        "reads_tested": tested_reads_count,
        "resolved": resolved,
        "forward": forward_readscount,
        "reverse": reverse_readscount,
        "no_hit": no_hit_count,
        "forward_pct_of_hit_reads": forward_pct_text,
        "min_forward_pct": args.min_forward_pct,
        "max_forward_pct": args.max_forward_pct,
        "hit_reads": hit_reads_count,
        "hit_pct_of_tested": hit_pct_text,
        "min_hit_pct": args.min_hit_pct,
        "report": report,
        "classification": classification,
    }

    writer = csv.DictWriter(
        sys.stdout, fieldnames=row, delimiter="\t", lineterminator="\n"
    )
    writer.writeheader()
    writer.writerow(row)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as error:
        sys.exit(f"Error: {error}")
