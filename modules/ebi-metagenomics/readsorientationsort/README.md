# READSORIENTATIONSORT

Prepare already-selected mixed-orientation paired-end rRNA reads for the CD
approach: combine the two forward groups and the matching two reverse groups
before one downstream DADA2 run.

## Interface

Inputs:

- `[meta, [R1, R2]]`: exactly two synchronized raw FASTQs; plain or gzip.
- A staged CM database with gathering cutoffs (production: the rRNA ribo.cm).

Outputs:

| Channel | Tuple |
| --- | --- |
| reads | `[meta, combined_forward, combined_reverse]` |
| a_reads | `[meta, read1fw, read2rv]` |
| b_reads | `[meta, read2fw, read1rv]` |
| rejected_reads | `[meta, rejected_original_R1, rejected_original_R2]` |
| tsv | `[meta, summary]` |
| decisions | `[meta, gzipped_pair_audit]` |
| cmsearch_tbl | `[meta, list_of_gzipped_chunk_tables]` |
| logs | `[meta, list_of_stdout_and_stderr_logs, commands_jsonl]` |

Infernal and Python versions are emitted to the versions topic and named version
outputs, following readsorientationcheck's conventions. The existing combined
Infernal/SeqKit/Python container is reused; SeqKit is not invoked by this module.

## Sorting rules

Every read from both mates is searched with `cmsearch --hmmonly --cut_ga`.
This means the full read set, using the project's HMM-only search mode.
The default `--z-mb 1000` is fixed across all search chunks. `--chunk-pairs`
defaults to 100000 and limits memory; it does not limit the total number of
reads processed. Read pairs never cross chunks.

Only `!` hits are accepted. For each mate, compare the maximum score on each
strand across models. Opposite-strand score ties remain unresolved.

- A: R1+ and R2-; forward is original R1 and reverse is original R2.
- B: R1- and R2+; forward is original R2 and reverse is original R1.
- Default `--pair-policy both`: retain only opposite resolved mate calls.
- `--pair-policy either`: additionally infer a no-hit mate from its resolved
  partner. Never override ties or same-strand conflicts.

Combined output order is all A pairs then all B pairs, identically in both
mates. Sequences and quality strings are unchanged. Headers become
`@PREFIX.PAIR_NUMBER/1` or `/2`; original headers and all decisions are audited.
Rejected original mates remain paired in separate FASTQs. Empty input or zero
retained pairs fails the process. Final FASTQs are reread and checked for gzip
integrity, matching names, lengths and pair accounting.

`sort_mixed_reads.py` is the module entry point. It imports the already-tested
functions from `prepare_mixed_orientation.py`, which remains alongside it.
It does not invoke the standalone detector/passthrough entry point and does
not generate a samplesheet. Neither helper starts Nextflow or submits Slurm jobs.

The process converts allocated CPUs to Infernal workers by subtracting its
master thread. An allocation of one CPU uses Infernal serial mode (`--cpu 0`).

## Calling workflow

Enable module binaries in the calling pipeline configuration:

```groovy
nextflow.enable.moduleBinaries = true
```

The pipeline/subworkflow owns detection and branching. Send only paired samples
classified `mixed` to READSORIENTATIONSORT. Retain the status of inconclusive
samples, including `insufficient_hits`, in the upstream report. Do not silently
relabel them as known non-mixed.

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
        ext.args = '--pair-policy both --z-mb 1000 --chunk-pairs 100000'
    }
}
```

Do not supply --sample, --r1, --r2, --cm, --cpu or --outdir through ext.args;
the process sets them from its staged inputs and resource allocation.

## Tests

From the nf-modules repository root, with the required tools installed:

```bash
nf-test test modules/ebi-metagenomics/readsorientationsort/tests/main.nf.test --profile docker
```

The six tests cover real cmsearch on both orientation groups, gzipped inputs,
multiple chunks, exact paired concatenation and sequence/quality preservation,
strict and inferred-mate policies, a custom prefix, serial cmsearch, rejection
of single-end metadata, zero retained pairs, and every stub output.
Assertions compare biological records and counts rather than timestamped gzip
byte hashes, so no snapshot file is required.

The existing 15 Python tests remain in tests/test_prepare_mixed_orientation.py.
Their fake cmsearch tests cover malformed FASTQs, gzip corruption, tied scores,
unexpected tables, duplicate IDs, command failure and additional edge cases.

References:

- https://www.nextflow.io/docs/latest/process.html
- https://www.nf-test.com/docs/testcases/nextflow_process/
- https://eddylab.org/infernal/Userguide.pdf
