# READSORIENTATIONSORT

Prepare already-selected mixed-orientation paired-end rRNA reads for the CD
approach: combine the two forward groups and the matching two reverse groups
before one downstream DADA2 run.

## Workflow

[![Workflow showing input and hit validation, the R1 coverage decision, all pair-policy outcomes, and final mate order](docs/orientation-workflow.svg)](docs/orientation-workflow.svg)

- [One-page guide (A4 PDF)](../../../docs/readsorientationsort/one-page-guide.pdf) summarizes the R1 coverage threshold, pair policies, and outputs.
- [Workflow diagram (A3 PDF)](../../../docs/readsorientationsort/orientation-workflow-A3.pdf) follows each validation check and decision through to the final FASTQs. [Editable Mermaid source](docs/orientation-workflow.mmd)
- [Detailed workflow (PDF)](../../../docs/readsorientationsort/workflow.pdf) documents each rule with source line references, test coverage, and discrepancies.

<details>
<summary>Original mixed-orientation sorting sketch</summary>

The sketch labels the sorting branch `> 50%`. The implemented rule is **≥ 50%** of R1 reads with an included hit. The upstream detector controls initial sampling. This module searches both complete mate files.

[![Original sketch showing passthrough, rejected pairs, group A in input order, and group B with mates swapped](docs/mixed_orientation_sorting.png)](docs/mixed_orientation_sorting.svg)

[Editable SVG](docs/mixed_orientation_sorting.svg) · [PNG](docs/mixed_orientation_sorting.png)

</details>

## Interface

Inputs:

- `[meta, [R1, R2]]`: exactly two synchronized raw FASTQs; plain or gzip.
- A staged CM database with gathering cutoffs (production: the rRNA ribo.cm).

Outputs:

| Channel        | Tuple                                                                         |
| -------------- | ----------------------------------------------------------------------------- |
| reads          | `[meta, output_R1, output_R2]`: sorted or original mates, according to status |
| classification | `[meta, classification]`: effective `mixed` or `not_mixed` status             |
| a_reads        | `[meta, read1fw, read2rv]`                                                    |
| b_reads        | `[meta, read2fw, read1rv]`                                                    |
| rejected_reads | `[meta, rejected_original_R1, rejected_original_R2]`                          |
| tsv            | `[meta, summary]`                                                             |
| decisions      | `[meta, gzipped_pair_audit]`                                                  |
| cmsearch_tbl   | `[meta, list_of_two_gzipped_mate_tables]`                                     |
| logs           | `[meta, list_of_two_cmsearch_logs]`                                           |

Infernal, SeqKit and Python versions are emitted to the versions topic and named
version outputs. The container images and Conda environment include GNU gzip
for compression and integrity checks. SeqKit handles FASTQ conversion and extraction.

## R1 hit coverage

Immediately after both complete cmsearch results are available and sorted by
pair number, Python counts R1 reads and R1 reads with at least one accepted
(`!`) hit. Each R1 read counts once, including a read with tied strand scores;
multiple model hits do not increase the count. R2 hits do not affect coverage.

`r1_hit_pct = 100 * r1_reads_with_hits / r1_reads`

The counting function only counts. Pair validation remains in `classify()`,
which also checks for empty R1 input before calculating the percentage.

- Below 50%: override the initial `mixed` status to `not_mixed`, with
  `override_reason=insufficient_hits` and `action=passthrough`.
- Exactly 50% or more: keep the initial `mixed` status and apply the sorting rules.

This operational override means there is insufficient hit support for sorting;
it does not establish that the reads are biologically non-mixed. The initial
status is retained in `initial_classification` for traceability.

In passthrough mode, `reads` emits `PREFIX.original_1.fastq.gz` and
`PREFIX.original_2.fastq.gz`, containing ALL original input reads in their
original mate order, with original headers, sequences and qualities. Existing
gzip files are copied unchanged; plain FASTQs are compressed. The `a_reads`,
`b_reads` and `rejected_reads` channels emit nothing for that sample. Reports,
cmsearch tables and logs are still emitted. Audit rows use group `passthrough`
and reason `insufficient_hits`; `output_id` is empty because no normalized
output identifier is assigned. `retained_pairs` includes all passthrough pairs;
A, B and rejected counts are zero for this branch.

The summary adds `initial_classification`, `classification`, `action`,
`override_reason`, `r1_reads`, `r1_reads_with_hits`, `r1_hit_pct` and
`passthrough_pairs`. Empty/mismatched inputs remain errors; adequate coverage
with zero usable pairs still fails. Coverage is calculated in a streaming
precheck; the sorted hits are then reread for the per-pair audit and routing.

## Sorting rules

For samples meeting the hit-coverage threshold, the module performs these steps:

1. SeqKit makes temporary numbered FASTQs, header lists and complete FASTAs.
   Temporary pair numbers distinguish duplicate original identifiers.
2. cmsearch searches the complete R1 FASTA and complete R2 FASTA, using
   `--hmmonly --cut_ga` and fixed `-Z 1000` by default.
3. Standard `sort` orders the hit tables by input pair number. Python reads
   headers and hit scores, then writes A, B and rejected pair-number lists,
   the audit and the summary. Python does not read or write FASTQ sequences.
4. SeqKit extracts the four retained groups and two rejected FASTQs, preserving
   input order within each group and normalizing retained mate suffixes.
5. `gzip` combines A then B into matching forward and reverse files.

This searches every input read, using the existing HMM-only mode; it does not
switch to full covariance-model alignment. SeqKit checks FASTQ structure;
Python checks paired identifiers and counts. Failure stops the task before
its `.partial` directory becomes the final output directory.

Python keeps only one pair's hit scores at a time. External sorting uses disk
and a 64 MB sorting buffer; SeqKit loads one group's numeric ID list into memory
for extraction. Temporary FASTQs, FASTAs and sorted tables need disk space and
are removed on success. The two compressed cmsearch tables and per-mate logs
are retained; Nextflow's `.command.sh` records the executed commands.

### Original files and cmsearch orientation calls

- R1 means a read from the original `reads_1.fastq` file.
- R2 means its matching mate from the original `reads_2.fastq` file.
- R1 and R2 identify the input files; they do not specify orientation.

A cmsearch hit is a match between a read and a model in the supplied
database. Only hits marked `!` (passing the inclusion threshold) are accepted.
For each read, compare the highest accepted score on each strand across models.
The winning strand determines the orientation call:
`+` means forward and `-` means reverse relative to the model.
Equal best scores on opposite strands remain unresolved.

### Where each read goes

R1/R2 identify the original input FASTQs; `+`/`-` are cmsearch strand
calls relative to the Rfam model.

- **A — keep mate order:** cmsearch identifies the read from original
  `reads_1` as forward relative to the Rfam model, and its mate from
  original `reads_2` as reverse. Send them to the forward and reverse
  outputs, respectively.

- **B — swap mate order:** cmsearch identifies the read from original
  `reads_1` as reverse relative to the Rfam model, and its mate from
  original `reads_2` as forward. Send original `reads_2` to the forward
  output and original `reads_1` to the reverse output.

Only output destinations change; sequences are not reverse-complemented.

Group A has the mate orientation expected downstream; group B has the
opposite mate orientation and requires swapping output destinations.
A mixed-orientation sample contains both types of pairs.

| Group | Original mate | cmsearch call | Intermediate FASTQ | Final FASTQ          |
| ----- | ------------- | ------------- | ------------------ | -------------------- |
| A     | R1            | `+`           | `read1fw.fastq.gz` | `forward_1.fastq.gz` |
| A     | R2            | `-`           | `read2rv.fastq.gz` | `reverse_2.fastq.gz` |
| B     | R1            | `-`           | `read1rv.fastq.gz` | `reverse_2.fastq.gz` |
| B     | R2            | `+`           | `read2fw.fastq.gz` | `forward_1.fastq.gz` |

Filenames omit the sample prefix. Final forward and reverse files both
concatenate group A followed by group B, preserving matching pair order.

Swapping changes only each mate's output destination: sequences are
not reverse-complemented, and quality strings remain unchanged.

### Pair retention and sequence preservation

- Default `pair_policy = 'both'`: retain only pairs with resolved,
  opposite orientation calls.
- `pair_policy = 'either'`: additionally retain a pair when one mate has a
  resolved call and the other has no accepted hit. Infer the no-hit mate
  to have the opposite orientation and assign the pair to A or B.
- Neither policy retains opposite-strand score ties or same-strand
  conflicts between mates.

No reads are reverse-complemented. Nucleotide sequences and quality
strings are written unchanged; group B mates simply switch output roles.

Retained read headers become `@ORIGINAL_ID/1` for forward reads
and `@ORIGINAL_ID/2` for reverse reads. Original headers and
orientation decisions are recorded in the audit file.

Rejected reads retain their original headers and remain paired in
separate FASTQs. Empty input, or zero retained pairs after the coverage check passes, fails the process.
The tests check final pair order, counts, gzip integrity and exact preservation
of sequences and qualities. No reads are reverse-complemented.

### Read identifiers

Retained reads keep their original identifier (the first header field, excluding
an existing `/1` or `/2` suffix). The forward output uses `@ORIGINAL_ID/1` and
the reverse output uses `@ORIGINAL_ID/2`. No sample prefix or pair number
replaces the original identifier. Any extra header description is preserved in
the audit file, rather than copied into the normalized output header.

Group B changes the output mate suffixes, not the original identifier. For
example, original `@ERR6090675.987/2` becomes `@ERR6090675.987/1` in the forward
output. Sequences and quality strings remain unchanged.

Temporary FASTA search IDs still use pair numbers to distinguish reads during
cmsearch, including repeated original IDs. These temporary IDs are not used as
output FASTQ identifiers. Duplicate original identifiers remain duplicates;
the audit's pair_number column distinguishes their occurrences.

## Implementation

`main.nf` runs the conversion, searches, extraction and concatenation.
`resources/usr/bin/classify_read_pairs.py` is the only Python helper: it checks
headers, interprets hits and writes pair decisions. The helper also checks full-search hit coverage and records the status override.
There is no standalone detector, samplesheet writer or SQLite index.

The process converts allocated CPUs to Infernal workers by subtracting its
master thread. An allocation of one CPU uses Infernal serial mode (`--cpu 0`).

## Calling workflow

Enable module binaries in the calling pipeline configuration:

```groovy
nextflow.enable.moduleBinaries = true
```

The pipeline/subworkflow owns detection and branching. Send only paired samples
initially classified `mixed` to READSORIENTATIONSORT. Its `reads` channel emits
either sorted reads or original mates, so both can continue to the common
pipeline entry point. Use `classification` and the summary from this module
as the effective status for those samples, overriding the earlier detector
status in the final report. Preserve detector statuses for samples that never
entered this module. The original detector report itself is not rewritten.

Convert the module's explicit forward/reverse outputs to the existing
`[meta, [R1, R2]]` shape before passing them to downstream processes:

```groovy
READSORIENTATIONSORT(ch_mixed_reads, ch_covariance_model)
ch_corrected_reads = READSORIENTATIONSORT.out.reads.map { meta, forward, reverse ->
    tuple(meta, [forward, reverse])
}
```

Here `ch_mixed_reads` is `[meta, [R1, R2]]` after selecting the detector's mixed
calls. The CM input should be reusable, for example a value channel. Combine
the corrected and bypassed read channels upstream of the common OTU/ASV entry
point. Preserve paired FASTQs before merging or primer trimming. This package
does not change the amplicon pipeline repository or add that integration.

Optional arguments belong in process configuration:

```groovy
process {
    withName: READSORIENTATIONSORT {
                ext.pair_policy = 'both'
        ext.z_mb = 1000
    }
}
```

Use `ext.pair_policy` and `ext.z_mb` rather than `ext.args`. The process sets
input paths, sample prefix and CPU allocation itself. `ext.prefix` changes
output filenames only, not original read identifiers.

## Tests

From the nf-modules repository root, with the required tools installed:

```bash
nf-test test modules/ebi-metagenomics/readsorientationsort/tests/main.nf.test --profile docker
```

The twelve nf-test cases use real SeqKit and cmsearch. They cover both orientation
groups, both policies, exact sequences and qualities, paired concatenation,
duplicate identifiers, CASAVA headers, empty groups, corrupted gzip, malformed
FASTQ, zero-hit passthrough, below/exactly 50% R1 coverage, single-end rejection,
prefixes and stub outputs.
Assertions compare reads and counts rather than timestamped gzip byte hashes.

The 19 unit tests in `tests/test_classify_read_pairs.py` cover all orientation
call combinations, best scores across models, inclusion flags, ties, malformed
hits, pairing checks, duplicate identifiers, empty input and R1-only coverage. Run them with:

```bash
python3 -m unittest discover -s modules/ebi-metagenomics/readsorientationsort/tests -p 'test_*.py' -v
```

References:

- https://www.nextflow.io/docs/latest/process.html
- https://www.nf-test.com/docs/testcases/nextflow_process/
- https://eddylab.org/infernal/Userguide.pdf
