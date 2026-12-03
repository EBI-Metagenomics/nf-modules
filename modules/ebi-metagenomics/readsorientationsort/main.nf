process READSORIENTATIONSORT {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/infernal_seqkit_python:a8730f828bc4151e' :
        'community.wave.seqera.io/library/infernal_seqkit_python:9fddb07b0b9b76de' }"

    input:
    tuple val(meta), path(reads, arity: '2', stageAs: 'reads??/*')
    path covariance_model

    output:
    tuple val(meta), path("${prefix}.orientation/*.forward_1.fastq.gz"), path("${prefix}.orientation/*.reverse_2.fastq.gz"), emit: reads
    tuple val(meta), path("${prefix}.orientation/*.read1fw.fastq.gz"), path("${prefix}.orientation/*.read2rv.fastq.gz"), emit: a_reads
    tuple val(meta), path("${prefix}.orientation/*.read2fw.fastq.gz"), path("${prefix}.orientation/*.read1rv.fastq.gz"), emit: b_reads
    tuple val(meta), path("${prefix}.orientation/*.rejected_1.fastq.gz"), path("${prefix}.orientation/*.rejected_2.fastq.gz"), emit: rejected_reads
    tuple val(meta), path("${prefix}.orientation/*.orientation_sort.tsv"), emit: tsv
    tuple val(meta), path("${prefix}.orientation/*.pair_decisions.tsv.gz"), emit: decisions
    tuple val(meta), path("${prefix}.orientation/cmsearch/*.tbl.gz", arity: '1..*'), emit: cmsearch_tbl
    tuple val(meta), path("${prefix}.orientation/cmsearch/*.log", arity: '2'), path("${prefix}.orientation/cmsearch/commands.jsonl"), emit: logs
    tuple val("${task.process}"), val('infernal'), eval("cmsearch -h | grep -o '^# INFERNAL [0-9.]*' | sed 's/^# INFERNAL *//'"), topic: versions, emit: versions_infernal
    tuple val("${task.process}"), val('python'), eval("python --version | sed 's/Python //g'"), topic: versions, emit: versions_python

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    if (meta.single_end == true) {
        error "READSORIENTATIONSORT requires paired-end reads"
    }
    if (!(prefix ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/)) {
        error "READSORIENTATIONSORT: invalid output prefix '${prefix}'"
    }
    // Infernal uses one master plus N workers; --cpu 0 is serial mode.
    def workers = Math.max(0, task.cpus - 1)
    def quote = { value -> "'" + value.toString().replace("'", "'\"'\"'") + "'" }
    """
    sort_mixed_reads.py \\
        ${args} \\
        --sample ${quote.call(prefix)} \\
        --r1 ${quote.call(reads[0])} \\
        --r2 ${quote.call(reads[1])} \\
        --cm ${quote.call(covariance_model)} \\
        --cpu ${workers} \\
        --outdir ${quote.call(prefix + '.orientation')}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    if (!(prefix ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/)) {
        error "READSORIENTATIONSORT: invalid output prefix '${prefix}'"
    }
    """
    mkdir -p ${prefix}.orientation/cmsearch
    for suffix in forward_1 reverse_2 read1fw read2rv read2fw read1rv rejected_1 rejected_2; do
        printf '' | gzip -n > ${prefix}.orientation/${prefix}.\${suffix}.fastq.gz
    done
    printf 'sample\\tinput_pairs\\tretained_pairs\\n${prefix}\\t0\\t0\\n' > ${prefix}.orientation/${prefix}.orientation_sort.tsv
    printf '' | gzip -n > ${prefix}.orientation/${prefix}.pair_decisions.tsv.gz
    printf '' | gzip -n > ${prefix}.orientation/cmsearch/${prefix}.chunk_000001.tbl.gz
    touch ${prefix}.orientation/cmsearch/cmsearch.stdout.log
    touch ${prefix}.orientation/cmsearch/cmsearch.stderr.log
    touch ${prefix}.orientation/cmsearch/commands.jsonl
    """
}
