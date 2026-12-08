#!/usr/bin/env python3
"""Classify paired reads from sorted cmsearch hits and SeqKit header lists."""

import argparse
import csv
import gzip
import math
import re
from collections import Counter
from contextlib import ExitStack
from itertools import groupby, zip_longest
from pathlib import Path


# Extracts the original read ID without /1 or /2 and checks that any mate label matches its input file.
def read_name(header, mate):
    # Extract the shared read ID for pairing checks and verify any R1/R2 label.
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


# Reads each cmsearch result and checks its format, score, temporary read ID and pair-number order.
def hit_rows(handle):
    # Read and validate cmsearch rows sorted by numeric input pair number.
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


# Uses only accepted (!) hits to determine the orientation of each mate in a pair.
def pair_calls(handle):
    # Keep only four best included scores at a time, one per mate and strand.
    for number, rows in groupby(hit_rows(handle), key=lambda row: row[0]):
        best = {}
        for _, mate, strand, score, inclusion in rows:
            key = (mate, strand)
            if inclusion == "!" and (key not in best or score > best[key]):
                best[key] = score
        first = orientation_call(best.get((1, "+")), best.get((1, "-")))
        second = orientation_call(best.get((2, "+")), best.get((2, "-")))
        yield number, first, second


# Compares the best scores on the two model strands and returns the stronger strand, a tie or no hit.
def orientation_call(plus, minus):
    # Resolve the best strand score, or return no_hit or tie.
    if plus is None and minus is None:
        return "no_hit"
    if minus is None or (plus is not None and plus > minus):
        return "+"
    if plus is None or minus > plus:
        return "-"
    return "tie"


# Applies the selected policy to assign the pair to A (keep mate order), B (swap mate order) or rejection, with a reason.
def choose_pair(first, second, policy):
    # Choose keep-order A, swap-order B or rejection, with a reason.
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


# Make sure we have enough / reasonable amount of reads with hits to sort them
def hit_coverage(args):
    """Count R1 reads and R1 reads with at least one accepted cmsearch hit."""
    with args.r1_names.open() as handle:
        r1_reads = sum(1 for _ in handle)

    r1_reads_with_hits = 0
    with args.hits.open() as handle:
        for pair_number, r1_call, r2_call in pair_calls(handle):
            if r1_call != "no_hit":
                r1_reads_with_hits += 1

    return r1_reads, r1_reads_with_hits


# Checks that input mates match, classifies every pair and writes group lists, the audit and summary counts.
def classify(args):
    """Check matching input headers and write group IDs, decisions and counts.
    # Settings in args (supplied by main.nf and parsed in main()):
    # args.sample      : Prefix for output filenames; does not replace original read IDs.
    # args.r1_names    : R1 header list containing temporary numbering and original headers.
    # args.r2_names    : Equivalent header list for R2.
    # args.hits        : Combined cmsearch results sorted by numeric input pair number.
    # args.outdir      : Existing directory for group lists, audit and summary.
    # args.pair_policy : "both" requires opposite resolved calls from both mates;
    #                    "either" also accepts one resolved mate with a no-hit partner.
    # All options are required except pair_policy, which defaults to "both".
    """

    # Start all pair counts and rejection-reason counts at zero.
    # Check coverage immediately after reading the full cmsearch results.
    # If less than half of the reads have  hits (bypass) - there is no point on sorting and treating them as mixed orientation
    r1_reads, r1_reads_with_hits = hit_coverage(args)
    if not r1_reads:
        raise ValueError("R1 input is empty")
    r1_hit_pct = 100 * r1_reads_with_hits / r1_reads
    bypass = r1_hit_pct < 50  # Strictly below 50%; no rounding.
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

    # Keep the files open while processing; close them automatically afterwards.
    with ExitStack() as stack:
        # Open the two header lists and get the first pair with cmsearch results.
        names = [
            stack.enter_context(path.open()) for path in (args.r1_names, args.r2_names)
        ]
        calls = pair_calls(stack.enter_context(args.hits.open()))
        hit = next(calls, None)

        # Create pair-number lists that SeqKit will use to extract each group.
        groups = {
            group: stack.enter_context((args.outdir / f"{group}.ids").open("w"))
            for group in ("A", "B", "rejected")
        }

        # Create the audit table linking original headers to each decision.
        audit_file = args.outdir / f"{args.sample}.pair_decisions.tsv.gz"
        audit = csv.writer(
            stack.enter_context(gzip.open(audit_file, "wt")), delimiter="\t"
        )
        audit.writerow(
            [
                "pair_number",
                "output_id",
                "original_r1_header",
                "original_r2_header",
                "r1_orientation",
                "r2_orientation",
                "group",
                "reason",
            ]
        )

        # Read corresponding R1 and R2 headers together, in input order.
        for number, pair in enumerate(zip_longest(*names), 1):
            headers = []

            # Check that both mates exist and their temporary numbering agrees.
            for mate, line in enumerate(pair, 1):
                if line is None:
                    raise ValueError("Input FASTQs have different lengths")
                temporary_id, separator, header = line.rstrip("\r\n").partition(" ")
                if temporary_id != f"{number}/{mate}" or not separator:
                    raise ValueError("Unexpected numbered read header")
                headers.append(header)

            # Check that the original identifiers belong to the same read pair.
            name = read_name(headers[0], 1)
            if name != read_name(headers[1], 2):
                raise ValueError(f"Input mate names disagree at pair {number}")

            # Use this pair's orientation calls, or no_hit if it has no results.
            first, second = "no_hit", "no_hit"
            if hit is not None and hit[0] == number:
                _, first, second = hit
                hit = next(calls, None)

            # Assign A (keep order), B (swap order), or rejection.
            if bypass:
                group, reason = "passthrough", "insufficient_hits"
            else:
                group, reason = choose_pair(first, second, args.pair_policy)

            # Save the pair number for extraction and its explanation for auditing.
            if not bypass:
                groups[group].write(f"{number}\n")
            audit.writerow(
                [
                    number,
                    name if group in ("A", "B") else "",
                    "@" + headers[0],
                    "@" + headers[1],
                    first,
                    second,
                    group,
                    reason,
                ]
            )

            # Update counts for this pair, its group and its decision reason.
            counts["input_pairs"] += 1
            counts[f"{group}_pairs"] += 1
            if not bypass:
                counts[reason] += 1

        # Any remaining hit refers to a pair absent from the input header lists.
        if hit is not None:
            raise ValueError(f"cmsearch target exceeds input pair count: {hit[0]}")

    # Stop if neither retained group contains any pairs.
    counts["retained_pairs"] = (
        counts["A_pairs"] + counts["B_pairs"] + counts["passthrough_pairs"]
    )
    if not counts["retained_pairs"]:
        raise ValueError("No usable pairs retained")

    # Prepare the sample summary and expected final FASTQ filenames.
    classification = "not_mixed" if bypass else "mixed"
    action = "passthrough" if bypass else "sorted"
    prefix = "original" if bypass else "forward"
    reverse_prefix = "original" if bypass else "reverse"
    (args.outdir / "classification.txt").write_text(classification + "\n")
    summary = {
        "sample": args.sample,
        "pair_policy": args.pair_policy,
        **counts,
        "initial_classification": "mixed",
        "classification": classification,
        "action": action,
        "override_reason": "insufficient_hits" if bypass else "none",
        "r1_reads": r1_reads,
        "r1_reads_with_hits": r1_reads_with_hits,
        "r1_hit_pct": f"{r1_hit_pct:.3f}",
        "retained_pct": (
            f"{100 * counts['retained_pairs'] / counts['input_pairs']:.3f}"
        ),
        "forward_file": f"{args.sample}.{prefix}_1.fastq.gz",
        "reverse_file": f"{args.sample}.{reverse_prefix}_2.fastq.gz",
    }

    # Write the column names and one summary row.
    with (args.outdir / f"{args.sample}.orientation_sort.tsv").open("w") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=summary, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerow(summary)


####################################################################
# Main part:
def main():
    """Parse the module's inputs and report validation failures."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--r1-names", type=Path, required=True)
    parser.add_argument("--r2-names", type=Path, required=True)
    parser.add_argument("--hits", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--pair-policy", choices=("both", "either"), default="both")
    args = parser.parse_args()
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", args.sample):
        parser.error("Invalid sample prefix")
    try:
        classify(args)
    except (OSError, ValueError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
