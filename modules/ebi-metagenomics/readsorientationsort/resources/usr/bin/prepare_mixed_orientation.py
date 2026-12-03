#!/usr/bin/env python3
"""Use an existing orientation call to prepare paired FASTQs for MGnify v6.

Python 3.9+, standard library only; cmsearch is needed only for mixed samples.
Run --help for arguments. See README.md for the biological decisions.
"""

import argparse
import csv
import gzip
import itertools
import json
import logging
import math
import re
import shlex
import shutil
import subprocess
import sys
from collections import Counter
from contextlib import ExitStack
from pathlib import Path

###################################################################
# Functions #######################################################

# Opens a plain or gzip-compressed FASTQ, detecting compression from its contents.
def open_reads(path):
    with path.open("rb") as handle:
        compressed = handle.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt", encoding="ascii") if compressed else path.open(encoding="ascii")


# Reads FASTQ records for a read and validates their structure, sequence/quality lengths and quality characters.
def records(path):
    with open_reads(path) as handle:
        for number, header in enumerate(handle, 1):
            sequence = handle.readline().rstrip("\r\n")
            separator = handle.readline().rstrip("\r\n")
            quality = handle.readline().rstrip("\r\n")
            header = header.rstrip("\r\n")
            if (not header.startswith("@") or not header[1:].split()
                    or not separator.startswith("+") or not sequence
                    or len(sequence) != len(quality)
                    or any(c.isspace() for c in sequence)
                    or any(not 33 <= ord(c) <= 126 for c in quality)):
                raise ValueError(f"{path}: invalid four-line FASTQ record {number}")
            yield header, sequence, separator, quality

# Extracts the pair ID from a header and checks any recognised mate-number annotation.
def read_name(header, mate):
    fields = header[1:].split()
    name = fields[0]
    if name.endswith(("/1", "/2")):
        if not name.endswith(f"/{mate}"):
            raise ValueError(f"Input R{mate} has wrong mate suffix: {header}")
        name = name[:-2]
    if len(fields) > 1 and re.match(r"^[12]:[YN]:", fields[1]):
        if not fields[1].startswith(f"{mate}:"):
            raise ValueError(f"Input R{mate} has wrong CASAVA mate field: {header}")
    return name

# Reads R1 and R2 together, checking matching pair IDs and equal record counts.
def paired_records(r1, r2):
    for number, pair in enumerate(itertools.zip_longest(records(r1), records(r2)), 1):
        first, second = pair
        if first is None or second is None:
            raise ValueError(f"Input FASTQs have different lengths at pair {number}")
        if read_name(first[0], 1) != read_name(second[0], 2):
            raise ValueError(f"Input mate names disagree at pair {number}: {first[0]} / {second[0]}")
        yield number, first, second

# Reads the sample’s existing orientation classification from arguments or a TSV.
def read_detection(args):
    if args.classification:
        return {"sample": args.sample, "classification": args.classification,
                "source": "explicit command-line classification"}
    with args.orientation_tsv.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not {"sample", "classification"}.issubset(reader.fieldnames or []):
            raise ValueError("Orientation TSV needs sample and classification columns")
        rows = [row for row in reader if row["sample"] == args.sample]
    if len(rows) != 1:
        raise ValueError(f"Expected exactly one orientation row for {args.sample}; found {len(rows)}")
    row = rows[0]
    if row["classification"] not in {"mixed", "not_mixed", "no_hits", "no_resolved_hits"}:
        raise ValueError(f"Unsupported classification: {row['classification']!r}")
    return row

# Converts accepted cmsearch hits into each read’s best-strand call, leaving score ties unresolved.
def parse_hits(table, first_pair, last_pair):
    """Use the maximum included bit score on each strand, across all models."""
    best = {}
    with table.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split()
            # cmsearch tblout: target=0, strand=9, score=14, inclusion=16.
            if len(fields) < 17 or fields[9] not in {"+", "-"} or fields[16] not in {"!", "?"}:
                raise ValueError(f"Malformed cmsearch row: {line.rstrip()}")
            match = re.fullmatch(r"([1-9][0-9]*)/([12])", fields[0])
            if not match or not first_pair <= int(match[1]) <= last_pair:
                raise ValueError(f"Unexpected cmsearch target: {fields[0]}")
            score = float(fields[14])
            if not math.isfinite(score):
                raise ValueError("Non-finite cmsearch bit score")
            if fields[16] != "!":
                continue
            scores = best.setdefault(fields[0], {})
            strand = fields[9]
            scores[strand] = max(score, scores.get(strand, -math.inf))
    calls = {}
    for target, scores in best.items():
        plus, minus = scores.get("+", -math.inf), scores.get("-", -math.inf)
        calls[target] = "+" if plus > minus else "-" if minus > plus else "tie"
    return calls


# Assigns a pair to A, B or rejected according to its orientation calls and pairing policy.
def choose_pair(first, second, policy):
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
        # Infer only a no-hit mate; never override a tie or a conflicting hit.
        return ("A" if first == "+" or second == "-" else "B"), "one_mate_inferred"
    return "rejected", "one_mate_no_hit"

# Writes a FASTQ record, optionally renaming it while preserving sequence and quality.
def write_record(handle, record, name=None, mate=None):
    header, sequence, separator, quality = record
    if name is not None:
        header, separator = f"@{name}/{mate}", "+"
    handle.write(f"{header}\n{sequence}\n{separator}\n{quality}\n")


# Runs cmsearch on a batch of paired reads, saves search records and returns orientation calls.
def search_chunk(chunk, args, work, chunk_number):
    fasta = work / "search.fa"
    table = work / "search.tbl"
    with fasta.open("w") as handle:
        for number, first, second in chunk:
            handle.write(f">{number}/1\n{first[1]}\n>{number}/2\n{second[1]}\n")
    command = shlex.split(args.cmsearch_command) + [
        "--cpu", str(args.cpu), "--noali", "--hmmonly", "--cut_ga",
        "-Z", str(args.z_mb), "--tblout", str(table), str(args.cm), str(fasta)]
    with (work / "commands.jsonl").open("a") as log:
        log.write(json.dumps({"chunk": chunk_number, "first_pair": chunk[0][0],
                              "last_pair": chunk[-1][0], "argv": command}) + "\n")
    logging.info("cmsearch chunk %d: pairs %d-%d (both mates)", chunk_number, chunk[0][0], chunk[-1][0])
    with (work / "cmsearch.stdout.log").open("a") as out, (work / "cmsearch.stderr.log").open("a") as err:
        subprocess.run(command, stdout=out, stderr=err, check=True)
    calls = parse_hits(table, chunk[0][0], chunk[-1][0])
    with table.open("rb") as source, gzip.open(work / f"chunk_{chunk_number:06d}.tbl.gz", "wb") as dest:
        shutil.copyfileobj(source, dest)
    fasta.unlink()
    table.unlink()
    return calls


# Concatenates FASTQs in the specified order into one gzip-compressed file.
def combine_fastqs(paths, destination):
    # Recompress into one gzip member for compatibility with downstream readers.
    with gzip.open(destination, "wb", compresslevel=6) as output:
        for path in paths:
            with gzip.open(path, "rb") as source:
                shutil.copyfileobj(source, output)

# Coordinates searching, sorting, renaming, auditing, combining and final pair validation.
def sort_mixed(args, staging):
    work = staging / "cmsearch"
    work.mkdir()
    labels = ("read1fw", "read2rv", "read1rv", "read2fw", "rejected_1", "rejected_2")
    paths = {label: staging / f"{args.sample}.{label}.fastq.gz" for label in labels}
    counts = Counter({key: 0 for key in (
        "input_pairs", "A_pairs", "B_pairs", "retained_pairs", "rejected_pairs",
        "both_mates", "one_mate_inferred", "tied_orientation", "no_hits",
        "same_strand_conflict", "one_mate_no_hit")})
    with ExitStack() as stack:
        outputs = {key: stack.enter_context(gzip.open(path, "wt", encoding="ascii")) for key, path in paths.items()}
        audit = csv.writer(stack.enter_context(gzip.open(staging / "pair_decisions.tsv.gz", "wt")), delimiter="\t")
        audit.writerow(["pair_number", "output_id", "original_r1_header", "original_r2_header",
                        "r1_orientation", "r2_orientation", "group", "reason"])
        pairs = paired_records(args.r1, args.r2)
        for chunk_number in itertools.count(1):
            chunk = list(itertools.islice(pairs, args.chunk_pairs))
            if not chunk:
                break
            calls = search_chunk(chunk, args, work, chunk_number)
            for number, first, second in chunk:
                call1, call2 = calls.get(f"{number}/1", "no_hit"), calls.get(f"{number}/2", "no_hit")
                group, reason = choose_pair(call1, call2, args.pair_policy)
                name = f"{args.sample}.{number}"
                audit.writerow([number, name if group != "rejected" else "", first[0], second[0], call1, call2, group, reason])
                counts["input_pairs"] += 1
                counts[reason] += 1
                if group == "A":
                    write_record(outputs["read1fw"], first, name, 1)
                    write_record(outputs["read2rv"], second, name, 2)
                elif group == "B":
                    write_record(outputs["read2fw"], second, name, 1)
                    write_record(outputs["read1rv"], first, name, 2)
                else:
                    write_record(outputs["rejected_1"], first)
                    write_record(outputs["rejected_2"], second)
                counts[f"{group}_pairs"] += 1
    counts["retained_pairs"] = counts["A_pairs"] + counts["B_pairs"]
    if counts["input_pairs"] != counts["retained_pairs"] + counts["rejected_pairs"]:
        raise ValueError("Pair accounting failed")
    if not counts["retained_pairs"]:
        raise ValueError("No usable pairs retained; no downstream samplesheet generated")
    forward = staging / f"{args.sample}.forward_1.fastq.gz"
    reverse = staging / f"{args.sample}.reverse_2.fastq.gz"
    combine_fastqs([paths["read1fw"], paths["read2fw"]], forward)
    combine_fastqs([paths["read2rv"], paths["read1rv"]], reverse)
    # Read through gzip CRCs and verify final mate IDs, order and count.
    verified = sum(1 for _ in paired_records(forward, reverse))
    if verified != counts["retained_pairs"]:
        raise ValueError("Final combined FASTQ count mismatch")
    return counts, args.outdir / forward.name, args.outdir / reverse.name
###################################################################


# Main | Runs the standalone sort-or-passthrough workflow and writes reports plus a samplesheet.
def main(args):
    detection = read_detection(args)
    mixed = detection["classification"] == "mixed"
    if mixed:
        if args.cm is None or not args.cm.is_file():
            raise ValueError("Mixed samples require --cm pointing to an existing rRNA CM database")
        if not shlex.split(args.cmsearch_command):
            raise ValueError("Empty cmsearch command")
        args.cm = args.cm.resolve()
    staging = args.outdir.with_name(args.outdir.name + ".partial")
    if args.outdir.exists() or staging.exists():
        raise ValueError("Output or .partial directory already exists; choose a new --outdir")
    staging.mkdir(parents=True)
    (staging / "detection.json").write_text(json.dumps(detection, indent=2) + "\n")
    metadata = {key: str(value) if isinstance(value, Path) else value for key, value in vars(args).items()}
    metadata["script_version"] = "1.0.0"
    (staging / "parameters.json").write_text(json.dumps(metadata, indent=2) + "\n")
    if mixed:
        counts, forward, reverse = sort_mixed(args, staging)
    else:
        logging.info("Detector status %s: validating and passing original FASTQs through", detection["classification"])
        count = sum(1 for _ in paired_records(args.r1, args.r2))
        if count == 0:
            raise ValueError("Input FASTQs are empty")
        counts = {"input_pairs": count, "retained_pairs": count, "rejected_pairs": 0}
        forward, reverse = args.r1, args.r2
    summary = {"sample": args.sample, "classification": detection["classification"],
               "action": "sorted" if mixed else "passthrough", "pair_policy": args.pair_policy,
               **counts, "fastq_1": str(forward), "fastq_2": str(reverse)}
    with (staging / "summary.tsv").open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=summary, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerow(summary)
    with (staging / "samplesheet.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["sample", "fastq_1", "fastq_2", "single_end"])
        writer.writerow([args.sample, forward, reverse, "false"])
    (staging / "SUCCESS").write_text("Validated paired FASTQs and samplesheet.\n")
    staging.rename(args.outdir)
    logging.info("Ready: %s", args.outdir / "samplesheet.csv")
    print(args.outdir / "samplesheet.csv")


# Reads and validates the standalone script’s command-line arguments.
def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--r1", type=Path, required=True)
    parser.add_argument("--r2", type=Path, required=True)
    trigger = parser.add_mutually_exclusive_group(required=True)
    trigger.add_argument("--orientation-tsv", type=Path, help="Existing detector TSV; selects the exact sample")
    trigger.add_argument("--classification", choices=["mixed", "not_mixed", "no_hits", "no_resolved_hits"],
                         help="Explicit result from an upstream detector, instead of TSV")
    parser.add_argument("--cm", type=Path, help="rRNA CM database with gathering cutoffs; required for mixed samples")
    parser.add_argument("--outdir", type=Path, required=True, help="NEW output directory; never overwritten")
    parser.add_argument("--cpu", type=int, default=4, help="cmsearch worker threads (allocate one additional CPU for its master thread)")
    parser.add_argument("--z-mb", type=float, default=1000, help="Fixed cmsearch -Z in Mb, including across chunks (default: 1000)")
    parser.add_argument("--chunk-pairs", type=int, default=100000, help="Pairs per search chunk; ALL chunks are processed")
    parser.add_argument("--cmsearch-command", default="cmsearch", help="Executable or quoted container command; executed without a shell")
    parser.add_argument("--pair-policy", choices=["both", "either"], default="both",
                        help="both: require opposite resolved mates; either: also infer a no-hit mate from its resolved partner")
    args = parser.parse_args()
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", args.sample):
        parser.error("Sample must start with a letter/digit and contain only letters, digits, _, . or -")
    if args.cpu < 1 or args.chunk_pairs < 1 or not math.isfinite(args.z_mb) or args.z_mb <= 0:
        parser.error("--cpu, --chunk-pairs and --z-mb must be positive (and finite)")
    args.r1, args.r2, args.outdir = args.r1.resolve(), args.r2.resolve(), args.outdir.resolve()
    if not args.r1.is_file() or not args.r2.is_file() or args.r1.samefile(args.r2):
        parser.error("--r1 and --r2 must be existing, distinct files")
    return args


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s: %(message)s")
    try:
        main(parse_args())
    except (OSError, EOFError, ValueError, UnicodeError, subprocess.CalledProcessError) as error:
        logging.error("%s", error)
        sys.exit(1)
