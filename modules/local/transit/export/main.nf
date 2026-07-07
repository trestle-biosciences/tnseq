process TRANSIT_EXPORT {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/transit:3.2.3--pyhdfd78af_0':
        'docker.io/trestlebiosciences/transit:1.0' }"

    input:
    // meta: id (design_id), contig, ref_condition, wigs (comma-sep filenames for this design)
    // wigs: all wig files staged in the work dir; the script selects the subset via meta.wigs
    tuple val(meta), path(design_file), path(prot), path(wigs)

    output:
    tuple val(meta), path("*.combined_wig.wig"), emit: combined_wigs
    tuple val("${task.process}"), val('transit'), eval("transit --version | sed 's/Version: v//'"), topic: versions,     emit: versions_transit_export

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    transit export combined_wig \\
        ${meta.wigs} \\
        ${prot} \\
        ${prefix}.combined_wig.wig \\
        $args
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.combined_wig.wig
    """
}
