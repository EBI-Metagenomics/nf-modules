process READSORIENTATIONSORT {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'oras://community.wave.seqera.io/library/infernal_seqkit_python_gzip:8781c2ce35f2cd15' :
        'community.wave.seqera.io/library/infernal_seqkit_python_gzip:550569d73ddc18a2' }"

    input:
    tuple val(meta), path(reads, arity: '1..2', stageAs: 'reads??/*')
    path covariance_model, stageAs: 'covariance_model'
    val pair_policy

    output:
    tuple val(meta), path("*.{forward_1,original_1}.fastq.gz"), path("*.{reverse_2,original_2}.fastq.gz"), emit: reads
    tuple val(meta), path("*.rejected_1.fastq.gz"), path("*.rejected_2.fastq.gz"), optional: true, emit: rejected_reads
    tuple val(meta), path("*.orientation_sort.tsv"), emit: tsv
    tuple val(meta), eval("cat classification.txt"), emit: classification
    tuple val(meta), path("*.pair_decisions.tsv.gz"), emit: decisions
    tuple val("${task.process}"), val('infernal'), eval("cmsearch -h | grep -o '^# INFERNAL [0-9.]*' | sed 's/^# INFERNAL *//'"), topic: versions, emit: versions_infernal
    tuple val("${task.process}"), val('python'), eval("python --version | sed 's/Python //g'"), topic: versions, emit: versions_python
    tuple val("${task.process}"), val('seqkit'), eval("seqkit version | sed 's/seqkit v//'"), topic: versions, emit: versions_seqkit

    when:
    !meta.single_end && (task.ext.when == null || task.ext.when)

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: meta.id
    """
    sample=${nextflow.util.Escape.path(prefix)}
    reads=(reads??/*)
    model=(covariance_model)
    if [[ -d covariance_model ]]; then
        model=(covariance_model/*.cm)
    fi

    for mate in 1 2; do
        seqkit fx2tab -j ${task.cpus} "\${reads[mate-1]}" -o "R\${mate}.tsv"
        # Only the search targets need unique names, because FASTQ IDs can repeat.
        awk -F '\\t' -v mate="\$mate" '
            { print ">" NR "/" mate; print \$(NF-1) }
            END { if (mate == 1) print NR > "R1.count" }
        ' "R\${mate}.tsv" > "R\${mate}.fasta"
        cmsearch --cpu ${task.cpus} --noali --hmmonly --cut_ga ${args} \\
            --tblout "R\${mate}.tbl" "\${model[@]}" "R\${mate}.fasta" > "R\${mate}.log"
    done

    LC_ALL=C sort -t / -k1,1n R1.tbl R2.tbl > hits.sorted.tbl
    classify_read_pairs.py --sample "\$sample" --pair-policy ${nextflow.util.Escape.path(pair_policy)} \\
        --r1 R1.tsv --r2 R2.tsv --r1-count "\$(cat R1.count)" --hits hits.sorted.tbl

    if [[ \$(cat classification.txt) == not_mixed ]]; then
        for mate in 1 2; do
            read=\${reads[mate-1]}
            case "\$read" in
                *.gz) cp "\$read" "\${sample}.original_\${mate}.fastq.gz" ;;
                *) gzip -c "\$read" > "\${sample}.original_\${mate}.fastq.gz" ;;
            esac
        done
    else
        cat B_1.fq.gz >> "\${sample}.forward_1.fastq.gz"
        cat B_2.fq.gz >> "\${sample}.reverse_2.fastq.gz"
    fi
    """

    stub:
    def prefix = task.ext.prefix ?: meta.id
    """
    sample=${nextflow.util.Escape.path(prefix)}
    echo mixed > classification.txt
    for suffix in forward_1 reverse_2 rejected_1 rejected_2; do
        gzip -c </dev/null > "\${sample}.\${suffix}.fastq.gz"
    done
    printf 'sample\\tinput_pairs\\tretained_pairs\\n%s\\t0\\t0\\n' "\$sample" > "\${sample}.orientation_sort.tsv"
    gzip -c </dev/null > "\${sample}.pair_decisions.tsv.gz"
    """
}
