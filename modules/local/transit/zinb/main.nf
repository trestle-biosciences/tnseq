process TRANSIT_ZINB {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/transit:3.2.3--pyhdfd78af_0':
        'docker.io/trestlebiosciences/transit:1.0' }"

    input:
    tuple val(meta), path(combined_wig), path(design_file), path(prot)

    output:
    tuple val(meta), path("*.zinb_out.tsv"), emit: zinb
    tuple val("${task.process}"), val('transit'), eval("transit --version | sed 's/Version: v//'"), topic: versions, emit: versions_transit_zinb

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    transit zinb \\
        $combined_wig \\
        $design_file \\
        $prot \\
        ${prefix}.zinb_out.tsv \\
        --ref ${meta.ref_condition} \\
        $args
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.zinb_out.tsv
    """
}
