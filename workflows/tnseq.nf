/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { FASTQC                 } from '../modules/nf-core/fastqc/main'
include { FASTQC as FASTQC_TRIM  } from '../modules/nf-core/fastqc/main'
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_tnseq_pipeline'
include { BOWTIE_BUILD           } from '../modules/nf-core/bowtie/build/main'
include { BOWTIE_ALIGN           } from '../modules/nf-core/bowtie/align/main'
include { CUSTOM_CATFASTA        } from '../modules/local/custom/catfasta/main'
include { CUTADAPT               } from '../modules/nf-core/cutadapt/main'    
include { SAMTOOLS_SORT          } from '../modules/nf-core/samtools/sort/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow TNSEQ {

    take:
    ch_samplesheet     // channel: samplesheet read in from --input
    ch_designs         // channel: experimental designs
    ch_tests_to_run    // channel: statistical tests to run
    ch_fastas_and_gffs // channel: reference FASTA and GFF files
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()

    ch_fastas_and_gffs
        .map { meta, fasta, gff -> [meta, fasta, gff] }
        .set { ch_references }

    ch_fastas_and_gffs
        .map { meta, fasta, _gff -> [meta, fasta] }
        .set { ch_fastas }

    ch_fastas_and_gffs
        .map { meta, _fasta, gff -> [meta, gff] }
        .set { ch_gffs }

    ch_fastas_and_gffs
        .map { _meta, fasta, _gff -> fasta }
        .collect()
        .set { ch_all_fastas }


    //
    // MODULE: Run FastQC
    //
    FASTQC(ch_samplesheet)
    // ch_multiqc_files = ch_multiqc_files.mix(FASTQC.out.zip.map{ _meta, file -> file })
    
    //
    // MODULE: CONCATENATE FASTA FILES
    //
    CUSTOM_CATFASTA(ch_all_fastas)

    //
    // MODULE: TRIM ADAPTERS WITH CUTADAPT
    //
    CUTADAPT(ch_samplesheet)
    ch_multiqc_files = ch_multiqc_files.mix(CUTADAPT.out.log.map { _meta, log -> log })

    //
    // MODULE: Post-trimming FastQC
    //
    FASTQC_TRIM(CUTADAPT.out.reads)
    ch_multiqc_files = ch_multiqc_files.mix(FASTQC_TRIM.out.zip.map { _meta, file -> file })

    //
    // MODULE: Run Bowtie Build
    //
    BOWTIE_BUILD (
        CUSTOM_CATFASTA.out.fasta
    )
   
    //
    // MODULE: Run Bowtie2 Align
    //
    BOWTIE_ALIGN (
        CUTADAPT.out.reads,
        BOWTIE_BUILD.out.index,
        params.save_unaligned
    )
    ch_multiqc_files = ch_multiqc_files.mix(BOWTIE_ALIGN.out.log.map { _meta, log -> log })

    //
    // MODULE: Sort BAM files
    //
    SAMTOOLS_SORT (
        BOWTIE_ALIGN.out.bam,
        Channel.value([ [], [], [] ]),
        'bai'
    )

    SAMTOOLS_SORT.out.bam
    .join(SAMTOOLS_SORT.out.index, by: [0])
    .set { ch_bam_bai }

    ch_bam_bai.view()


    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name:  'tnseq_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'tnseq'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )
    emit:multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
