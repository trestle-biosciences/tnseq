process CUSTOM_TRANSITPREP {
    tag "All Designs"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pandas:2.2.1':
        'quay.io/biocontainers/pandas:2.2.1' }"

    input:
    path fastas_and_gffs
    path design_file
    path tests_to_run

    output:
    path "all_designs.txt",  emit: all_designs
    path "*design.txt",      emit: all_design_files
    tuple val("${task.process}"), val('transit_prep.py'), eval("transit_prep.py --version | sed 's/.* //'"), topic: versions, emit: versions_transit_prep

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    transit_prep.py \\
        --design-file $design_file \\
        --tests-to-run $tests_to_run \\
        --fastas-and-gffs $fastas_and_gffs \\
        --outfile all_designs.txt \\
        $args
    """

    stub:
    """
    touch all_designs.txt
    touch stub_design.txt
    """
}
