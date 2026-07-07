process CUSTOM_CATFASTA {
    tag "All Fastas"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/ubuntu:22.04' :
        'docker.io/library/ubuntu:22.04' }"

    input:
    path(fastas)

    output:
    path("*.fasta"),                                                                                      emit: fasta
    tuple val("${task.process}"), val('gzip'), eval("gzip --version 2>&1 | head -n1 | sed 's/gzip //'"), topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: 'combined'
    """
    zcat -f ${fastas} > ${prefix}.fasta
    """

    stub:
    def prefix = task.ext.prefix ?: 'combined'
    """
    touch ${prefix}.fasta
    """
}
