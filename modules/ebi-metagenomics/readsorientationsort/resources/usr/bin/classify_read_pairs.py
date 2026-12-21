#!/usr/bin/env python3
"""Classify paired reads from cmsearch hits and SeqKit FASTQ records."""

import argparse
import csv
import gzip
import re
from array import array
from collections import Counter
from contextlib import ExitStack
from itertools import zip_longest
from pathlib import Path


def read_name(header: str, mate: int) -> str:
    """Return the shared read ID and check any mate label against the input file."""
    name, *description = header.split(maxsplit=2)
    if name.endswith(("/1", "/2")):
        if not name.endswith(f"/{mate}"):
            raise ValueError(f"Input R{mate} has wrong mate suffix: {header}")
        name = name[:-2]
    if description and re.match(r"^[12]:[YN]:", description[0]):
        if not description[0].startswith(f"{mate}:"):
            raise ValueError(f"Input R{mate} has wrong CASAVA mate field: {header}")
    if not name:
        raise ValueError("Empty original read identifier")
    return name


def read_calls(table: Path, pair_count: int) -> list[str]:
    """Return one strand call per input pair from a single mate's cmsearch table.

    Only hits marked ! meet the inclusion threshold. Opposite strands tied at
    the best bit score give a tie, regardless of the order of models or hits.
    """
    calls = ["no_hit"] * pair_count
    best_scores = array("d", [float("-inf")]) * pair_count
    with table.open() as rows:
        for line in rows:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.split(maxsplit=17)
            if fields[16] != "!":
                continue
            number = int(fields[0])
            if not 1 <= number <= pair_count:
                raise ValueError(f"cmsearch target outside input pair range: {number}")
            index = number - 1
            strand, score = fields[9], float(fields[14])
            if score > best_scores[index]:
                best_scores[index] = score
                calls[index] = strand
            elif score == best_scores[index] and strand != calls[index]:
                calls[index] = "tie"
    return calls


def choose_pair(first: str, second: str, policy: str) -> tuple[str, str]:
    """Assign a pair to A (keep mate order), B (swap mates), or rejection."""
    if first == "tie" or second == "tie":
        return "rejected", "tied_orientation"
    if (first, second) == ("+", "-"):
        return "A", "both_mates"
    if (first, second) == ("-", "+"):
        return "B", "both_mates"
    if first == second == "no_hit":
        return "rejected", "no_hits"
    if first == second:
        return "rejected", "same_strand_conflict"
    if policy == "either":
        return ("A" if first == "+" or second == "-" else "B"), "one_mate_inferred"
    return "rejected", "one_mate_no_hit"


def classify(args: argparse.Namespace) -> None:
    """Use R1 hit coverage to decide whether to pass through or sort the pairs.

    Each search table supplies calls indexed by input position, so duplicate
    read IDs remain independent. Stream the paired records once and record
    each decision. Below 50% coverage, pass through both original FASTQs.
    """
    r1_count = args.r1_count
    if not r1_count:
        raise ValueError("R1 input is empty")
    r1_calls, r2_calls = (read_calls(table, r1_count) for table in args.hits)
    r1_hit_count = r1_count - r1_calls.count("no_hit")
    bypass = 2 * r1_hit_count < r1_count
    counts = Counter(
        dict.fromkeys(
            (
                "input_pairs",
                "A_pairs",
                "B_pairs",
                "retained_pairs",
                "rejected_pairs",
                "passthrough_pairs",
                "both_mates",
                "one_mate_inferred",
                "tied_orientation",
                "no_hits",
                "same_strand_conflict",
                "one_mate_no_hit",
            ),
            0,
        )
    )

    with ExitStack() as stack:
        first_reads = stack.enter_context(args.r1.open())
        second_reads = stack.enter_context(args.r2.open())
        audit_path = args.outdir / f"{args.sample}.pair_decisions.tsv.gz"
        audit = csv.writer(
            stack.enter_context(gzip.open(audit_path, "wt")), delimiter="\t"
        )
        audit.writerow(
            (
                "pair_number",
                "output_id",
                "original_r1_header",
                "original_r2_header",
                "r1_orientation",
                "r2_orientation",
                "group",
                "reason",
            )
        )
        outputs = {}
        if not bypass:
            # Write group A directly to the final files. The process appends group B.
            filenames = {
                "A": (
                    f"{args.sample}.forward_1.fastq.gz",
                    f"{args.sample}.reverse_2.fastq.gz",
                ),
                "B": ("B_1.fq.gz", "B_2.fq.gz"),
                "rejected": (
                    f"{args.sample}.rejected_1.fastq.gz",
                    f"{args.sample}.rejected_2.fastq.gz",
                ),
            }
            for group, paths in filenames.items():
                for mate, filename in enumerate(paths, 1):
                    outputs[group, mate] = stack.enter_context(
                        gzip.open(args.outdir / filename, "wt", compresslevel=1)
                    )

        for number, pair in enumerate(zip_longest(first_reads, second_reads), 1):
            if None in pair:
                raise ValueError("Input FASTQs have different lengths")
            # SeqKit emits the full header, sequence and quality, in that order.
            records = [line.rstrip("\r\n").rsplit("\t", 2) for line in pair]
            headers = [record[0] for record in records]
            name = read_name(headers[0], 1)
            if name != read_name(headers[1], 2):
                raise ValueError(f"Input mate names disagree at pair {number}")
            first, second = r1_calls[number - 1], r2_calls[number - 1]
            if bypass:
                group, reason = "passthrough", "insufficient_hits"
            else:
                group, reason = choose_pair(first, second, args.pair_policy)
                # A keeps R1/R2 order, B swaps the mates, and rejected pairs keep their original headers.
                if group == "B":
                    records.reverse()
                for mate, (header, seq, qual) in enumerate(records, 1):
                    if group != "rejected":
                        header = f"{name}/{mate}"
                    outputs[group, mate].write(f"@{header}\n{seq}\n+\n{qual}\n")
                counts[reason] += 1
            counts[f"{group}_pairs"] += 1
            audit.writerow(
                (
                    number,
                    name if group in ("A", "B") else "",
                    "@" + headers[0],
                    "@" + headers[1],
                    first,
                    second,
                    group,
                    reason,
                )
            )

    counts["input_pairs"] = r1_count
    counts["retained_pairs"] = r1_count - counts["rejected_pairs"]
    if not counts["retained_pairs"]:
        raise ValueError("No usable pairs retained")
    classification = "not_mixed" if bypass else "mixed"
    (args.outdir / "classification.txt").write_text(classification + "\n")
    summary = {
        "sample": args.sample,
        "pair_policy": args.pair_policy,
        **counts,
        "initial_classification": "mixed",
        "classification": classification,
        "action": "passthrough" if bypass else "sorted",
        "override_reason": "insufficient_hits" if bypass else "none",
        "r1_reads": r1_count,
        "r1_reads_with_hits": r1_hit_count,
        "r1_hit_pct": f"{100 * r1_hit_count / r1_count:.3f}",
        "retained_pct": f"{100 * counts['retained_pairs'] / r1_count:.3f}",
        "forward_file": f"{args.sample}.{'original' if bypass else 'forward'}_1.fastq.gz",
        "reverse_file": f"{args.sample}.{'original' if bypass else 'reverse'}_2.fastq.gz",
    }
    with (args.outdir / f"{args.sample}.orientation_sort.tsv").open("w") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=summary, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerow(summary)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--r1", type=Path, required=True)
    parser.add_argument("--r2", type=Path, required=True)
    parser.add_argument("--r1-count", type=int, required=True)
    parser.add_argument(
        "--hits", nargs=2, metavar=("R1_TBL", "R2_TBL"), type=Path, required=True
    )
    parser.add_argument("--outdir", type=Path, default=Path("."))
    parser.add_argument("--pair-policy", choices=("both", "either"), required=True)
    try:
        classify(parser.parse_args())
    except (OSError, ValueError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
