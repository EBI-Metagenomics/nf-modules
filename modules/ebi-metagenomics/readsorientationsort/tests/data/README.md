# Test fixtures

RF00001.cm, mixed_1.fastq and mixed_2.fastq were copied without changes from
EBI-Metagenomics/nf-modules at commit
`9b6f21c8f76e51495b2727cfe437453fafdb961c`, directory:

https://github.com/EBI-Metagenomics/nf-modules/tree/9b6f21c8f76e51495b2727cfe437453fafdb961c/modules/ebi-metagenomics/readsorientationcheck/tests/data

The database is the small 5S rRNA Rfam RF00001 model already used by the detector
tests. It is a test fixture, not the production 16S/ribo.cm database.

The mixed fixture contains 24 pairs: the first 20 alternate between A and B;
the last four have no included hits. Expected strict output is 10 A pairs,
10 B pairs, and 4 rejected pairs using Infernal 1.1.5, --hmmonly --cut_ga -Z 1000.

one_mate_1.fastq and one_mate_2.fastq were constructed from the first mixed pair
and 120-N sequences to exercise mate inference and conflicts:

| Pair | R1     | R2     | both policy | either policy |
| ---- | ------ | ------ | ----------- | ------------- |
| 1    | +      | no hit | reject      | A             |
| 2    | no hit | -      | reject      | A             |
| 3    | -      | no hit | reject      | B             |
| 4    | no hit | +      | reject      | B             |
| 5    | no hit | no hit | reject      | reject        |
| 6    | +      | +      | reject      | reject        |
| 7    | +      | -      | A           | A             |
| 8    | -      | +      | B           | B             |

no_hits_1.fastq and no_hits_2.fastq contain one all-N pair. With no included R1
hit, coverage is 0%, so the module returns `not_mixed` and passes both original
reads through. All generated records use valid matching mate
names and quality strings of equal length to the sequence.
