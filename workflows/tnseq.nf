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
include { CUSTOM_BAMTOWIG        } from '../modules/local/custom/bamtowig/main'
include { TRANSIT_CONVERT        } from '../modules/local/transit/convert/main'
include { CUSTOM_TRANSITPREP     } from '../modules/local/custom/transitprep/main'
include { TRANSIT_EXPORT         } from '../modules/local/transit/export/main'
include { TRANSIT_ZINB           } from '../modules/local/transit/zinb/main'
include { TRANSIT_RESAMPLING     } from '../modules/local/transit/resampling/main'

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
        CUSTOM_CATFASTA.out.fasta.map { fasta -> [ [id: 'combined'], fasta ] }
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

    ch_bam_bai
    .combine(ch_fastas)
    .map { bam_meta, bam, bai, fasta_meta, fasta ->
        [ [sample_id: bam_meta.id, contig: fasta_meta.id], bam, bai, fasta ]
    }
    .set{ ch_bam_bai_fasta }

    // ch_bam_bai_fasta.view()

    CUSTOM_BAMTOWIG (
        ch_bam_bai_fasta,
        params.transposon_type,
        params.ta_position
    )

    CUSTOM_BAMTOWIG.out.transit_wig
        .map { meta, wig -> [ [id: meta.contig], wig ] }
        .groupTuple()
        .map { contig_meta, wigs -> [ contig_meta, wigs, wigs.collect { wig -> wig.name }.join(',') ] }
        .set { ch_all_wigs_by_contig }


    // // ch_all_wigs_by_contig.view()

    CUSTOM_BAMTOWIG.out.transit_wig
        .map {meta_, wig -> wig }
        .collect()
        .set { ch_all_wigs }
    
    // ch_all_wigs.view()

    // TRANSIT
    // 1. Create Combined Wig File
    // 2. GFF to Prot
    // 3. Run transit zinb 

    TRANSIT_CONVERT (
        ch_gffs
    )


    CUSTOM_TRANSITPREP (
        Channel.value(file(params.fastas_and_gffs)),
        Channel.value(file(params.designs)),
        Channel.value(file(params.tests_to_run))
    )
    
    //  Use this for zinb
    // CUSTOM_TRANSITPREP.out
    //     .all_designs
    //     .splitCsv(header: true)
    //     .map { row -> [row.contig,
    //                    row.design_id,
    //                    row.design_file,
    //                    row.ref_condition,
    //                    "${row.wigs}".replaceAll('-', ',')
    //     ]}
    //     .set { ch_all_designs }   


    // ch_all_designs.view()

    TRANSIT_CONVERT
        .out
        .prot
        .map {contig, prot -> [contig.id, prot]}
        .set { ch_prot }

    // UNCOMMENT FOR ZINB
    // ch_prot
    //     .cross( ch_all_designs )
    //     .map { it ->
    //         def meta = [
    //             id            : "${it[1][0]}__${it[1][1]}", // CONTIG__DESIGN_ID
    //             contig        : it[1][0], // CONTIG NAME
    //             design_id     : it[1][1], // DESIGN ID
    //             ref_condition : it[1][3], // REFERENCE CONDITION
    //             wigs          : it[1][4]  // WIG FILES (comma-sep filenames for this design)
    //         ]
    //         [ it[1][2], // DESIGN FILE NAME (key for cross-join with actual files)
    //           meta,
    //           it[0][1]  // PROT FILE
    //         ]
    //     }
    //     .set { ch_transit_inputs_keyed }

    // Resolve design file strings from the CSV into actual staged path objects
    
    // UNCOMMENT FOR ZINB
    // CUSTOM_TRANSITPREP.out.all_design_files
    //     .flatten()
    //     .map { f -> [f.name, f] }
    //     .cross(ch_transit_inputs_keyed)
    //     .map { design_tuple, transit_tuple ->
    //         [transit_tuple[1], design_tuple[1], transit_tuple[2]]
    //     }
    //     .set { ch_transit_inputs }

    // ch_transit_inputs.view()
    // ch_transit_inputs.combine( ch_all_wigs.toList() ).view()

    // UNCOMMENT FOR ZINB
    // TRANSIT_EXPORT (
    //     ch_transit_inputs.combine( ch_all_wigs.toList() )
    // )

    // UNCOMMENT FOR ZINB
    // TRANSIT_EXPORT.out.combined_wigs
    //     .map { meta, combined_wig -> [meta.id, meta, combined_wig] }
    //     .join(
    //         ch_transit_inputs.map { meta, design_file, prot -> [meta.id, design_file, prot] }
    //     )
    //     .map { _id, meta, combined_wig, design_file, prot -> [meta, combined_wig, design_file, prot] }
    //     .set { ch_zinb_inputs }

    // UNCOMMENT FOR ZINB
    // TRANSIT_ZINB (ch_zinb_inputs)


        // ── Resampling inputs (parallels ch_zinb_inputs) ──────────────────────────────

        // Carry the split wig lists through, keyed for cross-join with prot files
    // ── Select TnSeq differential method ──────────────────────────────────────────
    def valid_tnseq_methods = ['zinb', 'resampling']
    if (!valid_tnseq_methods.contains(params.tnseq_method)) {
        error "params.tnseq_method must be one of ${valid_tnseq_methods}, got '${params.tnseq_method}'"
    }
    log.info "TnSeq differential method: ${params.tnseq_method}"

    def ch_tnseq_results

    if ( params.tnseq_method == 'zinb' ) {

        // ---- existing ZINB wiring ----
        CUSTOM_TRANSITPREP.out
            .all_designs
            .splitCsv(header: true)
            .map { row -> [row.contig,
                        row.design_id,
                        row.design_file,
                        row.ref_condition,
                        "${row.wigs}".replaceAll('-', ',')
            ]}
            .set { ch_all_designs }

        ch_prot
            .cross( ch_all_designs )
            .map { it ->
                def meta = [
                    id            : "${it[1][0]}__${it[1][1]}",
                    contig        : it[1][0],
                    design_id     : it[1][1],
                    ref_condition : it[1][3],
                    wigs          : it[1][4]
                ]
                [ it[1][2], meta, it[0][1] ]
            }
            .set { ch_transit_inputs_keyed }

        CUSTOM_TRANSITPREP.out.all_design_files
            .flatten()
            .map { f -> [f.name, f] }
            .cross( ch_transit_inputs_keyed )
            .map { design_tuple, transit_tuple ->
                [ transit_tuple[1], design_tuple[1], transit_tuple[2] ]
            }
            .set { ch_transit_inputs }

        TRANSIT_EXPORT ( ch_transit_inputs.combine( ch_all_wigs.toList() ) )

        TRANSIT_EXPORT.out.combined_wigs
            .map { meta, combined_wig -> [meta.id, meta, combined_wig] }
            .join(
                ch_transit_inputs.map { meta, design_file, prot -> [meta.id, design_file, prot] }
            )
            .map { _id, meta, combined_wig, design_file, prot -> [meta, combined_wig, design_file, prot] }
            .set { ch_zinb_inputs }

        TRANSIT_ZINB ( ch_zinb_inputs )

        ch_tnseq_results = TRANSIT_ZINB.out.zinb

    } else {  // resampling

        // ---- existing resampling wiring (yours) ----
        CUSTOM_TRANSITPREP.out
            .all_designs
            .splitCsv(header: true)
            .map { row -> [row.contig,
                        row.design_id,
                        row.control_wigs.replaceAll('-', ','),
                        row.exp_wigs.replaceAll('-', ','),
                        row.ref_condition
            ]}
            .set { ch_resampling_designs }

        ch_prot
            .cross( ch_resampling_designs )
            .map { prot_tuple, design_tuple ->
                def meta = [
                    id            : "${design_tuple[1]}__${design_tuple[0]}",
                    contig        : design_tuple[0],
                    design_id     : design_tuple[1],
                    ref_condition : design_tuple[4],
                    control_wigs  : design_tuple[2],
                    exp_wigs      : design_tuple[3]
                ]
                [ meta, prot_tuple[1] ]
            }
            .set { ch_resampling_prot }

        ch_resampling_prot
            .combine( ch_all_wigs.toList() )
            .map { meta, prot, all_wigs ->
                def wanted = (meta.control_wigs.split(',') + meta.exp_wigs.split(',')) as Set
                def staged = all_wigs.findAll { it.name in wanted }
                def control_files = meta.control_wigs.split(',').collect { name -> staged.find { it.name == name } }
                def exp_files     = meta.exp_wigs.split(',').collect     { name -> staged.find { it.name == name } }
                [ meta, control_files, exp_files, prot ]
            }
            .set { ch_resampling_inputs }

        TRANSIT_RESAMPLING ( ch_resampling_inputs )

        ch_tnseq_results = TRANSIT_RESAMPLING.out.resampling
    }

    // ch_tnseq_results is now [meta, tsv] regardless of method — feed downstream.


    // See what's in the versions channel
    // channel.topic("versions")
    // .collect()
    // .view { versions ->
    //     "COLLECTED VERSIONS: ${versions.size()} items\n" + 
    //     versions.collect { "  - ${it}" }.join("\n")
    // }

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
