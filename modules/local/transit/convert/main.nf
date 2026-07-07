process TRANSIT_CONVERT {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/transit:3.2.3--pyhdfd78af_0':
        'docker.io/trestlebiosciences/transit:1.0' }"

    input:
    tuple val(meta), path(gff)

    output:
    tuple val(meta), path('*.prot'),                                                              emit: prot
    tuple val("${task.process}"), val('transit'), eval("transit --version | sed 's/Version: v//'"), topic: versions,     emit: versions_transit_convet

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    transit \\
        convert \\
        gff_to_prot_table \\
        $gff \\
        ${prefix}_prot_for_transit.prot \\
        $args
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_prot_for_transit.prot
    """
}
