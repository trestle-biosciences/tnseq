process CUSTOM_BAMTOWIG {
    tag "${meta.sample_id}_${meta.contig}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pysam:0.18.0--py39h5030a8b_2':
        'quay.io/biocontainers/pysam:0.18.0--py38h104f7d5_0' }"

    input:
    tuple val(meta), path(bam), path(bam_index), path(fasta)
    val transposon_type
    val ta_position

    output:
    tuple val(meta), path("*.wig"), emit: transit_wig
    path "*.log"                  , emit: log
    tuple val("${task.process}"), val('bam_to_wig.py'), eval("bam_to_wig.py --version | sed 's/.* //'"), topic: versions, emit: versions_bam_to_wig

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.contig}_${meta.sample_id}"
    """
    echo "Running bam_to_wig.py for ${meta.sample_id} on contig ${meta.contig}"
    bam_to_wig.py \\
        $bam \\
        --outfile ${prefix}.wig \\
        --transposon $transposon_type \\
        --fasta $fasta \\
        --ta-position $ta_position \\
        $args \\
        > ${prefix}.bam_to_wig.log
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.contig}_${meta.sample_id}"
    """
    touch ${prefix}.wig
    touch ${prefix}.bam_to_wig.log
    """
}
