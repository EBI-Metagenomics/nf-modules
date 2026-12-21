#!/usr/bin/env python3
"""Classify paired reads from sorted cmsearch hits and SeqKit FASTQ records."""

import argparse
import csv
import gzip
import math
import re
from collections import Counter
from collections.abc import Iterator
from contextlib import ExitStack
from itertools import groupby, zip_longest
from pathlib import Path
from typing import TextIO


def read_name(header: str, mate: int) -> str:
    """Return the shared read ID and check any mate label against the input file."""
    fields = header.split()
    if not fields:
        raise ValueError("Empty original read header")
    name = fields[0]
    if name.endswith(("/1", "/2")):
        if not name.endswith(f"/{mate}"):
            raise ValueError(f"Input R{mate} has wrong mate suffix: {header}")
        name = name[:-2]
    if len(fields) > 1 and re.match(r"^[12]:[YN]:", fields[1]):
        if not fields[1].startswith(f"{mate}:"):
            raise ValueError(f"Input R{mate} has wrong CASAVA mate field: {header}")
    if not name:
        raise ValueError("Empty original read identifier")
    return name


def hit_rows(handle: TextIO) -> Iterator[tuple[int, int, str, float, str]]:
    """Yield the pair number, mate, strand, bit score and inclusion flag from sorted tblout rows."""
    previous = 0
    for line in handle:
        if not line.strip() or line.startswith("#"):
            continue
        fields = line.split()
        # tblout: target=0, strand=9, score=14, inclusion=16.
        if (
            len(fields) < 17
            or fields[9] not in {"+", "-"}
            or fields[16] not in {"!", "?"}
        ):
            raise ValueError(f"Malformed cmsearch row: {line.rstrip()}")
        target = re.fullmatch(r"([1-9][0-9]*)/([12])", fields[0])
        if not target:
            raise ValueError(f"Unexpected cmsearch target: {fields[0]}")
        number, mate = map(int, target.groups())
        score = float(fields[14])
        if not math.isfinite(score):
            raise ValueError("Non-finite cmsearch bit score")
        if number < previous:
            raise ValueError("cmsearch rows are not sorted by pair number")
        previous = number
        yield number, mate, fields[9], score, fields[16]


def pair_calls(handle: TextIO) -> Iterator[tuple[int, str, str]]:
    """Call each mate from the best score on each strand. Infernal marks hits
    meeting the inclusion threshold with ! and other reported hits with ?.
    """
    for number, rows in groupby(hit_rows(handle), key=lambda row: row[0]):
        best = {}
        for _, mate, strand, score, inclusion in rows:
            key = (mate, strand)
            if inclusion == "!" and (key not in best or score > best[key]):
                best[key] = score
        first = orientation_call(best.get((1, "+")), best.get((1, "-")))
        second = orientation_call(best.get((2, "+")), best.get((2, "-")))
        yield number, first, second


def orientation_call(plus: float | None, minus: float | None) -> str:
    if plus is None and minus is None:
        return "no_hit"
    if minus is None or (plus is not None and plus > minus):
        return "+"
    if plus is None or minus > plus:
        return "-"
    return "tie"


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


def write_calls(hits: Path, calls: Path) -> int:
    """Save one call per hit pair and count R1s meeting the inclusion threshold."""
    r1_hit_count = 0
    with hits.open() as source, calls.open("w") as dest:
        for number, first, second in pair_calls(source):
            dest.write(f"{number}\t{first}\t{second}\n")
            if first != "no_hit":
                r1_hit_count += 1
    return r1_hit_count


def classify(args: argparse.Namespace) -> None:
    """Decide whether to sort from R1 hit coverage, then walk the mates in lockstep.

    Below 50% coverage the original FASTQs pass through, with a decision recorded
    for every pair. Otherwise each call keeps, swaps or rejects the pair. Keeping
    the calls in pair-number order lets duplicate read names remain independent
    and bounds memory even when processing large FASTQs.
    """
    calls_path = args.outdir / "calls.tsv"
    r1_hit_count = write_calls(args.hits, calls_path)
    r1_count = args.r1_count
    if not r1_count:
        raise ValueError("R1 input is empty")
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
        calls = csv.reader(stack.enter_context(calls_path.open()), delimiter="\t")
        hit = next(calls, None)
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
            first = second = "no_hit"
            if hit is not None and int(hit[0]) == number:
                _, first, second = hit
                hit = next(calls, None)
            if bypass:
                group, reason = "passthrough", "insufficient_hits"
            else:
                group, reason = choose_pair(first, second, args.pair_policy)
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
        if hit is not None:
            raise ValueError(f"cmsearch target exceeds input pair count: {hit[0]}")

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
    parser.add_argument("--hits", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, default=Path("."))
    parser.add_argument("--pair-policy", choices=("both", "either"), required=True)
    try:
        classify(parser.parse_args())
    except (OSError, ValueError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
