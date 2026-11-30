#!/usr/bin/env python3
"""Check whether the forward-strand percentage of the requested R1 reads falls inside the mixed range.

The input is the cmsearch tblout of the first N R1 reads. The reads must be in a FASTA file with
the record number as the ID (1, 2, 3, ...), so that repeated FASTQ names count independently.
"""

import argparse
import csv
import sys
from collections import defaultdict
from collections.abc import Iterable
from fractions import Fraction
from pathlib import Path
import logging


def count_reads(fasta: Path) -> int:
    """Count the FASTA records that were searched."""
    with fasta.open() as reads:
        return sum(1 for line in reads if line.startswith(">"))




def classify_reads(
    hits: Iterable[str], tested_reads_count: int, requested_reads_count: int, min_forward_pct: str, max_forward_pct: str) -> tuple[int, int, int, Fraction, str]:
    
    """Classify reads using an inclusive range of forward percentages."""
    min_forward = Fraction(min_forward_pct)
    max_forward = Fraction(max_forward_pct)


def classify_reads(
    hits: Iterable[str], tested_reads_count: int, requested_reads_count: int, min_forward_pct: str, max_forward_pct: str, min_hit_pct: str) -> tuple[int, int, int, Fraction, str]:
    """Require sufficient accepted hits, then classify the forward percentage."""
    min_forward = Fraction(min_forward_pct)
    max_forward = Fraction(max_forward_pct)
    min_hit = Fraction(min_hit_pct)

    best = defaultdict(dict)
    for line in hits:
        line = line.strip()
        if line.startswith("#") or not line:
            continue
        fields = line.split()

        # example cmsearch --tblout row:
        # 3 - 5S_rRNA RF00001 hmm 3 118 3 115 + - 6 0.68 0.1 77.8 1.8e-19 ! -
        # number of columns: 0-17, 17th being target description, but we don't use that info; could be 18 as well.
        # fields[9] is strand: the model matches the read in it's forward (+) or reverse (-) orientation.
        # fields[16] is inclusion flag: the hit passed the inclusion threshold. 
        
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
        read_id, strand, score = int(fields[0]), fields[9], float(fields[14])
        if not 1 <= read_id <= tested_reads_count:
            raise ValueError(f"Unexpected target ID in cmsearch output: {read_id}")
        if read_id not in best:
            best[read_id][strand] = score
        elif strand not in best[read_id] or score > best[read_id][strand]:
            best[read_id][strand] = score

    forward_readscount = reverse_readscount = 0
    for scores in best.values():
        # A missing strand ranks below every reported bit score.
        plus = scores.get("+", float("-inf"))
        minus = scores.get("-", float("-inf"))
        if plus > minus:
            forward_readscount += 1
        elif minus > plus:
            reverse_readscount += 1

    resolved = forward_readscount + reverse_readscount
    hit_reads_count = len(best)
    hit_percent = Fraction(100 * hit_reads_count, requested_reads_count)
    forward_percent = Fraction(100 * forward_readscount, requested_reads_count)

    if not best:
        classification = "no_hits"
    elif hit_percent < min_hit:
        classification = "insufficient_hits"
    elif not resolved:
        # Accepted hits exist, but all hit-bearing reads have tied strand scores.
        classification = "no_resolved_hits"
    else:
        mixed = min_forward <= forward_percent <= max_forward
        classification = "mixed" if mixed else "not_mixed"

    no_hit_count = tested_reads_count - len(best)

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
        help="FASTA of the reads searched by cmsearch, with record numbers as IDs",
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
        help="Number of R1 reads requested and denominator for the forward percentage (default: 2500)",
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
            "Minimum percentage of requested reads with at least one accepted cmsearch hit, inclusive (default: 50)"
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
            "Percentages must satisfy "
            "0 <= min-forward-pct <= max-forward-pct <= 100"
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
    return args


def main() -> None:
    args = parse_args()
    tested_reads_count = count_reads(args.fasta)

    with args.cmsearch_hits_tblout.open() as hits:
        (
            forward_readscount,
            reverse_readscount,
            no_hit_count,
            forward_percent,
            classification,
        ) = classify_reads(
            hits=hits,
            tested_reads_count=tested_reads_count,
            requested_reads_count=args.sampled_reads,
            
            min_forward_pct=args.min_forward_pct,
            max_forward_pct=args.max_forward_pct,
            min_hit_pct=args.min_hit_pct,
        )

    # Calculating the minimum percentage of reads with hits
    hit_reads_count = tested_reads_count - no_hit_count
    hit_percent = Fraction(100 * hit_reads_count, args.sampled_reads)

    row = {
        "sample": args.sample,
        "cm_database": args.cm_database,
        "reads_requested": args.sampled_reads,
        "reads_tested": tested_reads_count,
        "resolved": forward_readscount + reverse_readscount,
        "forward": forward_readscount,
        "reverse": reverse_readscount,
        "no_hit": no_hit_count,
        "forward_pct_of_requested": f"{float(forward_percent):.3f}",
        "min_forward_pct": args.min_forward_pct,
        "max_forward_pct": args.max_forward_pct,
        "hit_reads": hit_reads_count,
        "hit_pct_of_requested": f"{float(hit_percent):.3f}",
        "min_hit_pct": args.min_hit_pct,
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
