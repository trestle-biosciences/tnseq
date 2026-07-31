process TRANSIT_RESAMPLING {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/transit:3.2.3--pyhdfd78af_0':
        'docker.io/trestlebiosciences/transit:1.0' }"

    input:
    // control_wigs = reference-condition wigs, exp_wigs = treatment wigs, for ONE
    // contig/comparison. Splitting samples into the two groups happens upstream
    // (from designs.csv), mirroring how TRANSIT_ZINB's inputs are assembled.
    // prot is the per-contig prot table.
    tuple val(meta), path(control_wigs), path(exp_wigs), path(prot)

    output:
    tuple val(meta), path("*.resampling_out.tsv"), emit: resampling
    tuple val("${task.process}"), val('transit'), eval("transit --version | sed 's/Version: v//'"), topic: versions, emit: versions_transit_resampling

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // Build comma-separated wig lists from the staged files. `path` gives a list
    // when multiple files are staged; join their names for TRANSIT's CLI.
    def control_list = (control_wigs instanceof List) ? control_wigs.collect{ it.name }.join(',') : control_wigs.name
    def exp_list     = (exp_wigs     instanceof List) ? exp_wigs.collect{ it.name }.join(',')     : exp_wigs.name
    """
    transit resampling \\
        ${control_list} \\
        ${exp_list} \\
        $prot \\
        ${prefix}.resampling_out.tsv \\
        $args
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.resampling_out.tsv
    """
}