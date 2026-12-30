process CNVPYTOR_HISTOGRAM {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/cnvpytor:1.3.1--pyhdfd78af_1':
        'quay.io/biocontainers/cnvpytor:1.3.1--pyhdfd78af_1' }"

    input:
    tuple val(meta), path(pytor)
    val bin_sizes


    output:
    tuple val(meta), path("${pytor.baseName}.pytor")	, emit: pytor
    tuple val("${task.process}"), val('cnvpytor'), val('1.3.1'), emit: versions_cnvpytor, topic: versions
    // cnvpytor version is hardcoded due to this error when calling cnvpytor --version
    // > cnvpytor --version
    // 2026-03-13 16:14:08,088 - cnvpytor - ERROR - Some reference genome resource files are missing.
    // Run 'cnvpytor -download' as same user who has installed cnvpytor.

    when:
    task.ext.when == null || task.ext.when

    script:
    def bins = bin_sizes ?: '1000'
    """
    cnvpytor \\
        -root $pytor \\
        -his $bins
    """

    stub:
    """
    touch ${pytor.baseName}.pytor
    """
}
