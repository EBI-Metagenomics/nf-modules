process READSORIENTATIONSORT {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/infernal_seqkit_python_gzip:8781c2ce35f2cd15' :
        'community.wave.seqera.io/library/infernal_seqkit_python_gzip:550569d73ddc18a2' }"

    input:
    tuple val(meta), path(reads, arity: '2', stageAs: 'reads??/*')
    path covariance_model

    output:
    tuple val(meta), path("${prefix}.orientation/*.{forward_1,original_1}.fastq.gz"), path("${prefix}.orientation/*.{reverse_2,original_2}.fastq.gz"), emit: reads
    tuple val(meta), path("${prefix}.orientation/*.read1fw.fastq.gz"), path("${prefix}.orientation/*.read2rv.fastq.gz"), optional: true, emit: a_reads
    tuple val(meta), path("${prefix}.orientation/*.read2fw.fastq.gz"), path("${prefix}.orientation/*.read1rv.fastq.gz"), optional: true, emit: b_reads
    tuple val(meta), path("${prefix}.orientation/*.rejected_1.fastq.gz"), path("${prefix}.orientation/*.rejected_2.fastq.gz"), optional: true, emit: rejected_reads
    tuple val(meta), path("${prefix}.orientation/*.orientation_sort.tsv"), emit: tsv
    tuple val(meta), eval("cat ${prefix}.orientation/classification.txt"), emit: classification
    tuple val(meta), path("${prefix}.orientation/*.pair_decisions.tsv.gz"), emit: decisions
    tuple val(meta), path("${prefix}.orientation/cmsearch/*.tbl.gz", arity: '2'), emit: cmsearch_tbl
    tuple val(meta), path("${prefix}.orientation/cmsearch/*.log", arity: '2'), emit: logs
    tuple val("${task.process}"), val('infernal'), eval("cmsearch -h | grep -o '^# INFERNAL [0-9.]*' | sed 's/^# INFERNAL *//'"), topic: versions, emit: versions_infernal
    tuple val("${task.process}"), val('python'), eval("python --version | sed 's/Python //g'"), topic: versions, emit: versions_python
    tuple val("${task.process}"), val('seqkit'), eval("seqkit version | sed 's/seqkit v//'"), topic: versions, emit: versions_seqkit

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def policy = task.ext.pair_policy ?: 'both'
    def zMb = task.ext.z_mb == null ? 1000 : task.ext.z_mb
    if (meta.single_end == true) {
        error "READSORIENTATIONSORT requires paired-end reads"
    }
    if (!(prefix ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/)) {
        error "READSORIENTATIONSORT: invalid output prefix '${prefix}'"
    }
    if (!(policy in ['both', 'either'])) {
        error "READSORIENTATIONSORT: ext.pair_policy must be 'both' or 'either'"
    }
    if (!(zMb instanceof Number) || !Double.isFinite(zMb.doubleValue()) || zMb <= 0) {
        error "READSORIENTATIONSORT: ext.z_mb must be a positive finite number"
    }
    if (task.ext.args) {
        error "READSORIENTATIONSORT: replace ext.args with ext.pair_policy and ext.z_mb"
    }
    // Infernal uses one master plus N workers; --cpu 0 is serial mode.
    def workers = Math.max(0, task.cpus - 1)
    def quote = { value -> "'" + value.toString().replace("'", "'\"'\"'") + "'" }
    """
    set -euo pipefail
    test ! -e ${prefix}.orientation
    mkdir ${prefix}.orientation.partial
    mkdir ${prefix}.orientation.partial/{tmp,cmsearch}
    cd ${prefix}.orientation.partial

    # Temporary numeric IDs distinguish duplicate original identifiers.
    seqkit replace -j ${task.cpus} -p '^' -r '{nr}/1 ' ../${quote.call(reads[0])} -o tmp/R1.fastq
    seqkit replace -j ${task.cpus} -p '^' -r '{nr}/2 ' ../${quote.call(reads[1])} -o tmp/R2.fastq
    for mate in 1 2; do
        seqkit seq -j ${task.cpus} --name tmp/R\${mate}.fastq -o tmp/R\${mate}.names
        seqkit fq2fa -j ${task.cpus} tmp/R\${mate}.fastq -o tmp/R\${mate}.fasta
        cmsearch --cpu ${workers} --noali --hmmonly --cut_ga -Z ${zMb} \\
            --tblout cmsearch/${prefix}.R\${mate}.tbl \\
            ../${quote.call(covariance_model)} tmp/R\${mate}.fasta > cmsearch/R\${mate}.log 2>&1
    done

    # Disk-backed sorting lets Python examine one pair's hits at a time.
    LC_ALL=C sort -S 64M -T tmp -t / -k1,1n cmsearch/*.tbl > tmp/hits.sorted.tbl
    classify_read_pairs.py --sample ${prefix} --pair-policy ${policy} \\
        --r1-names tmp/R1.names --r2-names tmp/R2.names --hits tmp/hits.sorted.tbl --outdir .

    if [ "\$(cat classification.txt)" = not_mixed ]; then
        # Preserve all original reads, headers and mate order; normalize compression only.
        if gzip -t ../${quote.call(reads[0])} 2>/dev/null; then
            cp ../${quote.call(reads[0])} ${prefix}.original_1.fastq.gz
        else
            gzip -c ../${quote.call(reads[0])} > ${prefix}.original_1.fastq.gz
        fi
        if gzip -t ../${quote.call(reads[1])} 2>/dev/null; then
            cp ../${quote.call(reads[1])} ${prefix}.original_2.fastq.gz
        else
            gzip -c ../${quote.call(reads[1])} > ${prefix}.original_2.fastq.gz
        fi
    else
        # Select pairs in input order and normalize only retained mate suffixes.
        extract_group() {
            local mate=\$1 group=\$2 label=\$3 suffix=\$4
            local pattern='^[0-9]+/[12] ' replacement=''
            if [ "\$suffix" != 0 ]; then
                pattern='^[0-9]+/[12] (\\S+?)(/[12])?(\\s.*)?\$'
                replacement='\${1}/'"\$suffix"
            fi
            seqkit grep -j 1 --id-regexp '^([0-9]+)' -f "\$group.ids" "tmp/R\$mate.fastq" | \\
                seqkit replace -j 1 -p "\$pattern" -r "\$replacement" -o "${prefix}.\$label.fastq.gz"
        }
        extract_group 1 A read1fw 1
        extract_group 2 A read2rv 2
        extract_group 2 B read2fw 1
        extract_group 1 B read1rv 2
        extract_group 1 rejected rejected_1 0
        extract_group 2 rejected rejected_2 0

        gzip -cd ${prefix}.read1fw.fastq.gz ${prefix}.read2fw.fastq.gz | gzip -n > ${prefix}.forward_1.fastq.gz
        gzip -cd ${prefix}.read2rv.fastq.gz ${prefix}.read1rv.fastq.gz | gzip -n > ${prefix}.reverse_2.fastq.gz
    fi
    gzip -n cmsearch/*.tbl
    rm -r tmp A.ids B.ids rejected.ids
    cd ..
    mv ${prefix}.orientation.partial ${prefix}.orientation
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    if (!(prefix ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/)) {
        error "READSORIENTATIONSORT: invalid output prefix '${prefix}'"
    }
    """
    mkdir -p ${prefix}.orientation/cmsearch
    printf 'mixed\\n' > ${prefix}.orientation/classification.txt
    for suffix in forward_1 reverse_2 read1fw read2rv read2fw read1rv rejected_1 rejected_2; do
        printf '' | gzip -n > ${prefix}.orientation/${prefix}.\${suffix}.fastq.gz
    done
    printf 'sample\\tinput_pairs\\tretained_pairs\\n${prefix}\\t0\\t0\\n' > ${prefix}.orientation/${prefix}.orientation_sort.tsv
    printf '' | gzip -n > ${prefix}.orientation/${prefix}.pair_decisions.tsv.gz
    printf '' | gzip -n > ${prefix}.orientation/cmsearch/${prefix}.R1.tbl.gz
    printf '' | gzip -n > ${prefix}.orientation/cmsearch/${prefix}.R2.tbl.gz
    touch ${prefix}.orientation/cmsearch/R1.log
    touch ${prefix}.orientation/cmsearch/R2.log
    """
}
