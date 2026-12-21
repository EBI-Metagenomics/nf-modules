### Screen the first R1 reads

For paired-end input, the module samples R1 only. It converts the first `n_reads` records to FASTA, preserves their read IDs and searches them against the Rfam models. The classifier receives the sampled FASTA and the `cmsearch` hit table.

[![R1 screening from raw FASTQ through SeqKit and cmsearch to the classifier inputs](../../assets/readsorientationcheck/r1-screening.png)](../../assets/readsorientationcheck/r1-screening.png)

### Classify the sample

With the default thresholds, **more than 50%** of sampled R1 reads must have an accepted hit. Exactly 50% yields `not_mixed` with an insufficient-hits report. Once coverage passes, each read contributes once. A tie between strands counts toward the hit total. If any reads resolve, the classifier calls the sample `mixed` when the forward count is 40–60% of all reads with hits, inclusive.

[![Python classifier decisions for empty input, insufficient hits, tied strand scores and the forward percentage](../../assets/readsorientationcheck/orientation-classification.png)](../../assets/readsorientationcheck/orientation-classification.png)

The module writes the sample summary to `*.orientation.tsv`, saves the hit table as `*.cmsearch.tbl.gz` and emits the classification to Nextflow.
