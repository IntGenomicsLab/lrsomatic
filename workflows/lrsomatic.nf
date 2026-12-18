/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_lrsomatic_pipeline'
include { getGenomeAttribute     } from '../subworkflows/local/utils_nfcore_lrsomatic_pipeline'
include { aaDataRepoMd5          } from '../subworkflows/local/utils_nfcore_lrsomatic_pipeline'
include { reportGenePanelTokens  } from '../subworkflows/local/utils_nfcore_lrsomatic_pipeline'
include { reportGenePanelIsFile  } from '../subworkflows/local/utils_nfcore_lrsomatic_pipeline'
include { reportEntries          } from '../subworkflows/local/utils_nfcore_lrsomatic_pipeline'
include { isCram                 } from '../subworkflows/local/utils_nfcore_lrsomatic_pipeline'
include { resolveVepPlugins; validateVepPluginParams } from '../subworkflows/local/utils_nfcore_lrsomatic_pipeline'
include { padfootGenome; padfootAnnotationOk } from '../subworkflows/local/utils_nfcore_lrsomatic_pipeline'
include { shatterseekGenome      } from '../subworkflows/local/utils_nfcore_lrsomatic_pipeline'
include { hmfReportFiles; hmfAnnotationOk; hmfNeedsLiftover; hmfLiftoverChain; hmfLiftedFiles; hmfDefaultBundle; hmfHostedFiles } from '../subworkflows/local/utils_nfcore_lrsomatic_pipeline'
include { validateClairstoCnaResources; validateSampleModels } from '../subworkflows/local/utils_nfcore_lrsomatic_pipeline'
include { PREPARE_VEP_PLUGINS    } from '../subworkflows/local/prepare_vep_plugins'

//
// IMPORT MODULES
//
include { SAMTOOLS_MERGE                    } from '../modules/nf-core/samtools/merge/main'
include { SAMTOOLS_INDEX as SAMTOOLS_INDEX_MERGE } from '../modules/nf-core/samtools/index/main'
include { MINIMAP2_INDEX                    } from '../modules/nf-core/minimap2/index/main'
include { MINIMAP2_ALIGN                    } from '../modules/nf-core/minimap2/align/main'
include { CRAMINO as CRAMINO_PRE            } from '../modules/local/cramino/main'
include { CRAMINO as CRAMINO_POST           } from '../modules/local/cramino/main'
include { NANOPLOT as NANOPLOT_PRE          } from '../modules/nf-core/nanoplot/main'
include { NANOPLOT as NANOPLOT_POST         } from '../modules/nf-core/nanoplot/main'
include { MOSDEPTH                          } from '../modules/nf-core/mosdepth/main'
include { ASCAT                             } from '../modules/nf-core/ascat/main'
include { ECDNA                             } from '../subworkflows/local/ecdna'
include { PREPARE_AA_DATA_REPO              } from '../subworkflows/local/prepare_aa_data_repo'
include { SEVERUS                           } from '../modules/nf-core/severus/main.nf'
include { METAEXTRACT                       } from '../modules/local/metaextract/main'
include { CLAIRSTO_CNA_RESOURCES            } from '../modules/local/clairsto/cna_resources/main'
include { WAKHAN                            } from '../modules/local/wakhan/main'
include { LRSOMATICREPORT                   } from '../modules/local/lrsomaticreport/main'
include { FIBERSEQ                          } from '../subworkflows/local/fiberseq'
include { ENSEMBLVEP_VEP as SOMATIC_VEP     } from '../modules/nf-core/ensemblvep/vep/main.nf'
include { ENSEMBLVEP_VEP as GERMLINE_VEP    } from '../modules/nf-core/ensemblvep/vep/main.nf'
include { ENSEMBLVEP_VEP as SV_VEP          } from '../modules/nf-core/ensemblvep/vep/main.nf'
include { ENSEMBLVEP_VEP as VEP_SAVANA      } from '../modules/nf-core/ensemblvep/vep/main.nf'
include { WHATSHAP_STATS                    } from '../modules/nf-core/whatshap/stats/main'
include { MODKIT_PILEUP                     } from '../modules/nf-core/modkit/pileup/main'
include { BCFTOOLS_VIEW as SIGNATURES_BCFTOOLS_VIEW } from '../modules/nf-core/bcftools/view/main'
include { SIGPROFILER_MATRIXGENERATOR       } from '../modules/local/sigprofiler/matrixgenerator/main'
include { SIGPROFILER_ASSIGNMENT            } from '../modules/local/sigprofiler/assignment/main'

//
// IMPORT SUBWORKFLOWS
//
include { PREPARE_REFERENCE_FILES         } from '../subworkflows/local/prepare_reference_files'
include { PREPARE_ANNOTATION              } from '../subworkflows/local/prepare_annotation'
include { PREPARE_SIGNATURES              } from '../subworkflows/local/prepare_signatures'
include { BAM_STATS_SAMTOOLS              } from '../subworkflows/nf-core/bam_stats_samtools/main'
include { TUMORONLY_SMALLVAR              } from '../subworkflows/local/tumor_only/tumoronly_smallvar'
include { PAIRED_SMALLVAR_SOMATIC         } from '../subworkflows/local/paired/paired_smallvar_somatic'
include { PAIRED_SMALLVAR_GERMLINE        } from '../subworkflows/local/paired/paired_smallvar_germline'
include { PHASING_HAPLOTYPING             } from '../subworkflows/local/phasing_haplotyping'
include { TUMORONLY_SAVANA                } from '../subworkflows/local/tumor_only/tumoronly_savana'
include { PAIRED_SAVANA                   } from '../subworkflows/local/paired/paired_savana'
include { DMR                             } from '../subworkflows/local/dmr'
include { PADFOOT_ANNOTATION              } from '../subworkflows/local/padfoot_annotation'
include { RECONPLOT_FIGURES               } from '../subworkflows/local/reconplot_figures'
include { SHATTERSEEK_CHROMOTHRIPSIS      } from '../subworkflows/local/shatterseek_chromothripsis'
// Last (new includes go here): keeps the eval numbering above unchanged, so older work dirs still -resume
include { PREPARE_ALIGNED                } from '../modules/local/prepare_aligned/main'
include { validateSkipAlignment           } from '../subworkflows/local/utils_nfcore_lrsomatic_pipeline'
include { HMF_LIFTOVER                    } from '../modules/local/hmf_liftover/main'
include { HMF_BUNDLE                      } from '../modules/local/hmf_bundle/main'



/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow LRSOMATIC {

    take:
    ch_samplesheet // channel: samplesheet read in from --input
    // Channel format is [[meta], [bam]].
    // Where [meta] is [id, paired_data, method, specs, type]

    main:

    def clair3_modelMap = [
        'dna_r10.4.1_e8.2_400bps_sup@v5.2.0': 'r1041_e82_400bps_sup_v520',
        'dna_r10.4.1_e8.2_400bps_sup@v5.0.0': 'r1041_e82_400bps_sup_v500',
        'dna_r10.4.1_e8.2_400bps_sup@v4.3.0': 'r1041_e82_400bps_sup_v430',
        'dna_r10.4.1_e8.2_400bps_sup@v4.2.0': 'r1041_e82_400bps_sup_v420',
        'dna_r10.4.1_e8.2_400bps_sup@v4.1.0': 'r1041_e82_400bps_sup_v410',
        'dna_r10.4.1_e8.2_260bps_sup@v4.0.0': 'r1041_e82_260bps_sup_v400',
        'hifi_revio'                        : 'hifi'
    ]

    def clairs_modelMap = [
        'dna_r10.4.1_e8.2_260bps_sup@v4.0.0': 'ont_r10_dorado_sup_4khz',
        'dna_r10.4.1_e8.2_400bps_sup@v4.1.0': 'ont_r10_dorado_sup_4khz',
        'dna_r10.4.1_e8.2_400bps_sup@v4.2.0': 'ont_r10_dorado_sup_5khz_ssrs',
        'dna_r10.4.1_e8.2_400bps_sup@v4.3.0': 'ont_r10_dorado_sup_5khz_ssrs',
        'dna_r10.4.1_e8.2_400bps_sup@v5.0.0': 'ont_r10_dorado_sup_5khz_ssrs',
        'dna_r10.4.1_e8.2_400bps_sup@v5.2.0': 'ont_r10_dorado_sup_5khz_ssrs',
        'hifi_revio'                        : 'hifi_revio_ssrs'

    ]

    // Load in igenomes
    params.fasta = getGenomeAttribute('fasta')
    params.genome_name = getGenomeAttribute('genome_name')
    def ascat_allele_files = params.ascat_allele_files ?: getGenomeAttribute('ascat_alleles')
    def ascat_loci_files = params.ascat_loci_files ?: getGenomeAttribute('ascat_loci')
    def ascat_gc_file = params.ascat_gc_file ?: getGenomeAttribute('ascat_loci_gc')
    def ascat_rt_file = params.ascat_rt_file ?: getGenomeAttribute('ascat_loci_rt')
    params.centromere_bed = getGenomeAttribute('centromere_bed')
    params.pon_file = getGenomeAttribute('pon_file')
    params.bed_file = getGenomeAttribute('bed_file')
    params.savana_contigs = getGenomeAttribute('savana_contigs')
    params.savana_g1000_vcf = getGenomeAttribute('savana_g1000_vcf')
    // Locals, not params: reassigning a param declared in nextflow.config is a no-op
    def dmr_cpg_islands_bed = params.dmr_cpg_islands_bed ?: getGenomeAttribute('dmr_cpg_islands_bed')
    def dmr_gencode_gene_bed = params.dmr_gencode_gene_bed ?: getGenomeAttribute('dmr_gencode_gene_bed')
    params.vep_genome = getGenomeAttribute('vep_genome')
    params.vep_species = getGenomeAttribute('vep_species')
    params.sigprofiler_genome = getGenomeAttribute('sigprofiler_genome')
    params.sigprofiler_genome_url = getGenomeAttribute('sigprofiler_genome_url')
    params.coral_ref = getGenomeAttribute('coral_ref')
    params.ac_ref = getGenomeAttribute('ac_ref')
    // A local: aaDataRepoMd5() in the utils script cannot see a param assigned here
    def aa_data_repo_url = getGenomeAttribute('aa_data_repo_url')

    // Resolved once here to avoid a HEAD request per default plugin URL, and passed straight to
    // the VEP tasks: conf/modules.config closures do not see a param assigned here.
    validateVepPluginParams()
    vep_plugins = resolveVepPlugins()

    vep_custom = params.vep_custom != null ? file(params.vep_custom) : []
    vep_custom_tbi = params.vep_custom_tbi != null ? file(params.vep_custom_tbi) : []

    // Convert comma-separated caller strings to lists for internal use
    params.germline_var_keep = params.germline_var_keep instanceof List
        ? params.germline_var_keep
        : params.germline_var_keep.tokenize(',').collect { it.trim() }
    params.somatic_var_keep = params.somatic_var_keep instanceof List
        ? params.somatic_var_keep
        : params.somatic_var_keep.tokenize(',').collect { it.trim() }

    // Without --genome or --clairsto_pon_vcfs ClairS-TO falls back to its bundled GRCh38 PoNs
    def pon_files = []
    def pon_flags = []
    if (params.clairsto_pon_vcfs != null) {
        pon_files = params.clairsto_pon_vcfs.split(',').collect { f -> file(f.trim()) }
        if (params.clairsto_pon_flags != null) {
            pon_flags = params.clairsto_pon_flags.split(',').collect { f -> f.trim() }
        } else if (params.genome == 'GRCh38') {
            pon_flags = ["True", "True", "False", "False"]
        } else if (params.genome == 'CHM13') {
            pon_flags = ["True", "True", "False", "False", "False"]
        } else {
            pon_flags = pon_files.collect { "False" }
        }
    }
    else if (params.genome == 'GRCh38') {
        pon_files  = [
            getGenomeAttribute('gnomad'),
            getGenomeAttribute('dbsnp'),
            getGenomeAttribute('onekgenomes'),
            getGenomeAttribute('colors'),
        ]
        pon_flags = [
            "True",
            "True",
            "False",
            "False"
        ]
    }
    else if (params.genome == 'CHM13') {
        pon_files  = [
            getGenomeAttribute('gnomad'),
            getGenomeAttribute('dbsnp'),
            getGenomeAttribute('onekgenomes'),
            getGenomeAttribute('colors'),
            getGenomeAttribute('asap')
        ]
        pon_flags = [
            "True",
            "True",
            "False",
            "False",
            "False"
        ]
    }
    if (pon_files.size() != pon_flags.size()) {
        error "PoN VCFs and allele flags must have same length"
    }
    channel
        .of( tuple(pon_files, pon_flags) )
        .set { clairsto_pon_channel }
    // clairsto_pon_channel: [ [pon_vcf_path, ...], [is_population_allele_flag, ...] ]  -- flag: population database (true) or PoN artefact file (false)

    // Verdict's loci/allele/GC set (--cna_resource_dir): the image ships GRCh38, so only another assembly needs one,
    // and only with --skip_ascat, since otherwise CLAIRSTO_VERDICT_TAG tags from ASCAT's tables instead.
    clairsto_cna_dir = params.skip_ascat && params.clairsto_cna_resources
        ? validateClairstoCnaResources(params.clairsto_cna_resources)
        : null
    if (params.clairsto_cna_resources && !params.skip_ascat) {
        log.warn("--clairsto_cna_resources is ignored without --skip_ascat: Verdict's germline tagging then comes from ASCAT's purity and copy number.")
    }
    // Tumour-only DeepVariant germline calls are adjudicated only by DeepSomatic's verdict; warn once if it is not run
    if (params.germline_var_keep.contains('deepvariant') && !params.somatic_var_keep.contains('deepsomatic')) {
        ch_samplesheet
            .filter { meta, _bams -> !meta.paired_data }
            .first()
            .subscribe { meta, _bams ->
                log.warn("Tumour-only samples (e.g. ${meta.id}) use DeepVariant germline calls without DeepSomatic's verdict, so they may include somatic variants. Add 'deepsomatic' to --somatic_var_keep to filter them.")
            }
    }
    // CHM13 has no ascat_loci_rt attribute, so the built set is GC-only by construction
    build_clairsto_cna = clairsto_cna_dir == null && params.genome == 'CHM13' && params.skip_ascat

    // CoRAL seeds from ASCAT's copy number, so it cannot run without it
    if (!params.skip_coral && params.skip_ascat) {
        error("CoRAL seeds from ASCAT's copy-number segments. Remove --skip_ascat, or add --skip_coral.")
    }
    // Gurobi needs a licence file; SCIP, the default, needs nothing
    if (!params.skip_coral && params.coral_solver == 'gurobi_direct' && !params.gurobi_license) {
        error("--coral_solver gurobi_direct needs a licence: pass --gurobi_license <path to gurobi.lic>, or use the default --coral_solver scip.")
    }

    // A missing set would leave the join below waiting forever, so CLAIRSTO would silently never run
    if (build_clairsto_cna) {
        def missing_ascat = ['ascat_alleles': ascat_allele_files,
                             'ascat_loci': ascat_loci_files,
                             'ascat_loci_gc': ascat_gc_file].findAll { _attr, value -> !value }.keySet()
        if (missing_ascat) {
            error("ClairS-TO's Verdict module needs ${missing_ascat.join(', ')} for ${params.genome}: set them in the genome config, or pass a prepared directory with --clairsto_cna_resources.")
        }
    }

    // DeepSomatic PON channel: user-supplied VCF paths, or empty list (process falls back to container defaults)
    ds_pon_files = params.deepsomatic_pon_vcfs != null
        ? params.deepsomatic_pon_vcfs.split(',').collect { f -> file(f.trim()) }
        : params.genome == 'CHM13'
            ? [
                getGenomeAttribute('gnomad'),
                getGenomeAttribute('dbsnp'),
                getGenomeAttribute('onekgenomes'),
                getGenomeAttribute('colors'),
                getGenomeAttribute('asap')
              ]
            : []
    // Several population VCFs are merged inside DEEPSOMATIC_MAKEEXAMPLES/POSTPROCESSVARIANTS (DeepSomatic allows no chromosome overlap)
    channel.value( [[:], ds_pon_files] ).set { ds_pon_channel }
    // ds_pon_channel: [[:], [vcf_path, ...]] or [[:], []]  -- unmerged PON VCFs; [] uses the container's GRCh38 defaults (tumor-only)

    ch_versions = channel.empty()
    ch_multiqc_files = channel.empty()

    //
    // MODULE: METAEXTRACT
    //
    // extracts the base calling model from the bam files

    // MODULE: METAEXTRACT (label: process_single)
    // Input:  [meta, [bam...]]
    //         [meta, fasta] or [[:], []]  -- params.fasta only for CRAM input, to check its @SQ M5s; PREPARE_REFERENCE_FILES
    //                                        needs this module's basecall model, so the raw (possibly gzipped) FASTA is used
    ch_samplesheet
        .multiMap { meta, bams ->
            reads: [ meta, bams ]
            fasta: isCram(bams) ? [ [ id: 'fasta' ], file(params.fasta, checkIfExists: true) ] : [ [:], [] ]
        }
        .set { ch_metaextract_in }

    METAEXTRACT( ch_metaextract_in.reads, ch_metaextract_in.fasta )

    basecall_meta = METAEXTRACT.out.meta_ext
    // basecall_meta: [meta, basecall_model_str, kinetics_str]
    //   basecall_model_str -- e.g. "dna_r10.4.1_e8.2_400bps_sup@v5.0.0" or "hifi_revio"
    //   kinetics_str       -- "true" if PacBio kinetics tags present, else "false"

    ch_samplesheet
        .join(basecall_meta)
        .map { meta, bam, basecall_model_meta, kinetics_meta ->
            // Same unset test as PREPARE_REFERENCE_FILES, so both pick the same model and the combine keys agree
            def clair3_model_unset = !meta.clair3_model || meta.clair3_model.toString().trim() in ['', '[]']
            def chosen_clair3_model = clair3_model_unset ? clair3_modelMap.get(basecall_model_meta) : meta.clair3_model
            def chosen_clairSTO_model = meta.clairSTO_model ?: clairs_modelMap.get(basecall_model_meta)
            def chosen_clairS_model = meta.clairS_model ?: clairs_modelMap.get(basecall_model_meta)
            def meta_new =[ id: meta.id,
                            paired_data: meta.paired_data,
                            type: meta.type,
                            platform: meta.platform,
                            sex: meta.sex,
                            fiber: meta.fiber,
                            replicate: meta.replicate,
                            n_replicates: meta.n_replicates,
                            clair3_model: chosen_clair3_model,
                            clairS_model: chosen_clairS_model,
                            clairSTO_model: chosen_clairSTO_model,
                            kinetics: kinetics_meta]
            return[ meta_new, bam ]
        }
        .set{ch_samplesheet}
    // ch_samplesheet (updated): [meta, [bam...]]
    //   meta fields: id, paired_data, type, platform, sex, fiber, replicate,
    //                clair3_model, clairS_model, clairSTO_model, kinetics
    //   bams are grouped per sample (multiple runs merged into a list)

    // Fail fast if a sample's BAMs resolve to different caller models; they key the pairing joins
    ch_samplesheet
        .map { meta, _bam -> meta }
        .collect()
        .map { metas -> validateSampleModels(metas) }

    // --skip_alignment: rows must be aligned and not read by fibertools-rs
    if (params.skip_alignment) {
        ch_samplesheet
            .map { meta, _bams -> [ [ meta.id, meta.type, meta.replicate ], meta ] }
            .join(METAEXTRACT.out.aligned_input.map { meta, aligned -> [ [ meta.id, meta.type, meta.replicate ], aligned ] }, failOnMismatch: true)
            .map { _key, meta, aligned -> validateSkipAlignment(meta, aligned) }
    }

    //
    // SUBWORKFLOW: PREPARE_REFERENCE_FILES -- decompress and index the FASTA, fetch Clair3 models, unpack ASCAT references
    // Input:  params.fasta, ASCAT file paths, basecall_meta, clair3_modelMap
    // Output: .prepped_fasta           -- [[:], fasta]
    //         .prepped_fai             -- [[:], fai]
    //         .clair3_models           -- [meta(id=model_name), model_dir or []]  -- [] = bundled with the Clair3 image
    //         .allele_files / .loci_files / .gc_file / .rt_file  -- flat file collections
    //

    PREPARE_REFERENCE_FILES (
        params.fasta,
        ascat_allele_files,
        ascat_loci_files,
        ascat_gc_file,
        ascat_rt_file,
        build_clairsto_cna,
        basecall_meta,
        clair3_modelMap
    )

    //
    // MODULE: CLAIRSTO_CNA_RESOURCES (label: process_single)
    // Lays the ASCAT loci/allele/GC set out as the directory Verdict expects
    //
    if (build_clairsto_cna) {
        // Each emits one list of paths; merge()/combine() would flatten them, so key on a shared meta and join
        cna_key = [ id: params.genome ]
        CLAIRSTO_CNA_RESOURCES(
            PREPARE_REFERENCE_FILES.out.loci_files.map { files -> [ cna_key, files ] }
                .join( PREPARE_REFERENCE_FILES.out.allele_files.map { files -> [ cna_key, files ] } )
                .join( PREPARE_REFERENCE_FILES.out.gc_file.map { files -> [ cna_key, files ] } )
        )
        // .first(): a process output is a queue channel, so CLAIRSTO would run once in total
        clairsto_cna_channel = CLAIRSTO_CNA_RESOURCES.out.cna_resources.first()
        ch_versions = ch_versions.mix(CLAIRSTO_CNA_RESOURCES.out.versions)
    }
    else {
        clairsto_cna_channel = channel.value( [ [:], clairsto_cna_dir ?: [] ] )
    }
    // clairsto_cna_channel: [meta, cna_resource_dir] or [[:], []]  -- [] uses the image's own set

    clair3_models = PREPARE_REFERENCE_FILES.out.clair3_models
    // clair3_models: [meta(id=clair3_model_name), model_dir or []]  -- [] = bundled with the Clair3 image

    ch_nanoplot_pre_txt = channel.empty()

    // Under --skip_alignment the input is the alignment, so CRAMINO_POST covers it
    if (!params.skip_qc && !params.skip_cramino && !params.skip_alignment) {

        //
        // MODULE: CRAMINO_PRE (label: process_medium)
        // Input:  [meta, [bam...]]  -- pre-alignment input BAMs/CRAMs
        //         [meta, fasta] or [[:], []]  -- the reference only for an aligned CRAM whose contigs it matches (METAEXTRACT's
        //                                        M5 check); BAM and unaligned CRAM need none
        // Output: cramino_pre.out.arrow -- [meta, arrow_file] (feather format stats)
        //

        // ch_samplesheet's meta has gained the model fields since METAEXTRACT, so join on the fields both keep
        ch_samplesheet
            .map { meta, bams -> [ [ meta.id, meta.type, meta.replicate ], meta, bams ] }
            .join(METAEXTRACT.out.decode_with_fasta.map { meta, decode -> [ [ meta.id, meta.type, meta.replicate ], decode ] }, failOnMismatch: true)
            .map { _key, meta, bams, decode_with_fasta -> [ meta, bams, decode_with_fasta ] }
            .combine(PREPARE_REFERENCE_FILES.out.prepped_fasta)
            .multiMap { meta, bams, decode_with_fasta, meta_fasta, fasta ->
                reads: [ meta, bams ]
                fasta: decode_with_fasta == 'true' ? [ meta_fasta, fasta ] : [ [:], [] ]
            }
            .set { ch_cramino_pre_in }

        CRAMINO_PRE( ch_cramino_pre_in.reads, ch_cramino_pre_in.fasta )

        if (!params.skip_nanoplot) {

            //
            // MODULE: NANOPLOT_PRE (label: process_low)
            // Input:  CRAMINO_PRE.out.arrow -- [meta, arrow_file]
            // Output: nanoplot HTML/txt reports
            //

            NANOPLOT_PRE(CRAMINO_PRE.out.arrow)

            ch_nanoplot_pre_txt = NANOPLOT_PRE.out.txt

        }

    }

    // Replicates are aligned separately (unique @RG each) and merged after; the fiber-seq block below may override ch_ubams
    ch_ubams = ch_samplesheet

    vep_cache = channel.empty()

    if (!params.skip_vep) {

        // SUBWORKFLOW: PREPARE_ANNOTATION
        // Validates or downloads the VEP cache directory
        // Output: .vep_cache -- path to VEP cache root directory
        PREPARE_ANNOTATION (
            params.vep_cache,
            params.vep_cache_version,
            params.vep_genome,
            params.vep_args,
            params.vep_species,
            params.download_vep_cache
        )
        ch_versions = ch_versions.mix(PREPARE_ANNOTATION.out.versions)
        // Wrap VEP cache path in a tuple with empty meta for use in ENSEMBLVEP_VEP
        vep_cache = PREPARE_ANNOTATION.out.vep_cache.map {cache -> [[:], cache] }
        // vep_cache: [[:], cache_dir_path]  -- empty meta + VEP cache directory

    }

    ch_versions = ch_versions.mix(PREPARE_REFERENCE_FILES.out.versions)
    ch_fasta = PREPARE_REFERENCE_FILES.out.prepped_fasta  // [[:], fasta]
    ch_fai   = PREPARE_REFERENCE_FILES.out.prepped_fai    // [[:], fai]

    // ASCAT reference files -- flat path collections (no meta wrapper), passed directly to ASCAT module
    allele_files = PREPARE_REFERENCE_FILES.out.allele_files  // [path, ...]  -- per-chromosome allele files
    loci_files   = PREPARE_REFERENCE_FILES.out.loci_files    // [path, ...]  -- per-chromosome loci files
    gc_file      = PREPARE_REFERENCE_FILES.out.gc_file       // [path, ...]  -- GC correction ([] if skipped)
    rt_file      = PREPARE_REFERENCE_FILES.out.rt_file       // [path, ...]  -- RT correction ([] if skipped)

    //
    // SUBWORKFLOW: FIBERSEQ -- m6A, nucleosome and FIRE calling per replicate; aligned input that fibertools-rs reads
    // is first cut to primary records as BAM (SAMTOOLS_VIEW_FIBERPREP, which decodes CRAM)
    //
    if (!params.skip_fiber) {
        FIBERSEQ (
            ch_samplesheet,
            METAEXTRACT.out.aligned_input,
            METAEXTRACT.out.decode_with_fasta,
            METAEXTRACT.out.m6a_calls,
            ch_fasta,
            ch_fai
        )
        ch_ubams = FIBERSEQ.out.bams
    }
    //
    // MODULE: MINIMAP2_ALIGN (label: process_high) -- once per replicate; @RG encodes sample, type and replicate
    // Input:  [meta_with_replicate, bam]  -- unaligned BAM per replicate
    //         ch_fasta     -- [[:], fasta]
    //         bam_format=params.aligned_format ('cram' or 'bam'), bam_index_extension='crai' or 'bai'
    // Output: .cram / .bam -- [meta_with_replicate, alignments]  -- coordinate-sorted; CRAM is reference-compressed
    //         .index       -- [meta_with_replicate, crai or bai]
    //

    def aligned_index = params.aligned_format == 'cram' ? 'crai' : 'bai'

    // MINIMAP2_ALIGN-only meta keys for ext.args/ext.args3; the subMap after alignment drops them again
    ch_ubams
        .map { meta, bams -> [ [ meta.id, meta.type, meta.replicate ], meta, bams ] }
        .join(METAEXTRACT.out.aligned_input.map { meta, aligned -> [ [ meta.id, meta.type, meta.replicate ], aligned ] }, failOnMismatch: true)
        .join(basecall_meta.map { meta, model, _kinetics -> [ [ meta.id, meta.type, meta.replicate ], model ] }, failOnMismatch: true)
        .map { _key, meta, bams, aligned, model ->
            def model_str = model ? model.toString().trim() : ''
            def extra = (aligned == 'true' ? [ aligned_input: true ] : [:]) +
                (meta.platform == 'ont' && model_str ? [ basecall_model: model_str ] : [:])
            return [ extra ? meta + extra : meta, bams ]
        }
        .set { ch_minimap2_in }
    // ch_minimap2_in: [meta_with_replicate (+ aligned_input, basecall_model where they apply), bam_or_cram]

    ch_minimap2_in
        .branch { _meta, _bams ->
            prepare: params.skip_alignment
            align:   true
        }
        .set { ch_align_branch }

    MINIMAP2_ALIGN (
        ch_align_branch.align,
        ch_fasta,
        params.aligned_format,
        aligned_index,
        "",
        ""
    )

    // MODULE: PREPARE_ALIGNED -- --skip_alignment: the input alignment, checked against --fasta, in MINIMAP2_ALIGN's output form
    PREPARE_ALIGNED (
        ch_align_branch.prepare,
        ch_fasta.join(ch_fai).first(),
        params.aligned_format
    )

    // Join alignments with index, drop the replicate field, group per sample; single-replicate samples skip SAMTOOLS_MERGE.
    // Downstream tuples keep the [meta, bam, bai] names whichever format --aligned_format picks; every consumer
    // reads CRAM through the same slots.
    MINIMAP2_ALIGN.out.bam
        .mix(MINIMAP2_ALIGN.out.cram)
        .join(MINIMAP2_ALIGN.out.index)
        .mix(PREPARE_ALIGNED.out.alignment.join(PREPARE_ALIGNED.out.index))
        .map { meta, bam, bai ->
            def new_meta = meta.subMap('id',
                            'paired_data',
                            'type',
                            'platform',
                            'sex',
                            'fiber',
                            'clair3_model',
                            'clairS_model',
                            'clairSTO_model',
                            'n_replicates')
            // groupKey: release each sample as soon as its own replicates arrive, not when all samples have
            return [groupKey(new_meta, new_meta.n_replicates), bam, bai]
        }
        .groupTuple()
        .map { meta, bams, bais ->
            [meta, bams.flatten(), bais.flatten()]
        }
        .branch { _meta, bams, _bais ->
            single:   bams.size() == 1
            multiple: bams.size() > 1
        }
        .set { ch_aligned_split }
    // ch_aligned_split.single:   [meta, [bam], [bai]]  -- one replicate; pass through
    // ch_aligned_split.multiple: [meta, [bam...], [bai...]]  -- merge needed

    // Single-replicate: unwrap lists to scalar paths
    ch_aligned_split.single
        .map { meta, bams, bais -> [meta, bams[0], bais[0]] }
        .set { ch_single_indexed }

    //
    // MODULE: SAMTOOLS_MERGE (label: process_low) -- replicate identity survives via the unique @RG lines
    // Input:  [meta, [cram...], [crai...]]  -- grouped replicate alignments + indices
    //         [meta, fasta, fai, gzi]         -- reference to decode CRAM inputs and encode a merged CRAM
    // Output: .cram / .bam -- [meta, alignments]  -- merged (output format follows the input extension)
    //
    SAMTOOLS_MERGE(
        ch_aligned_split.multiple,
        ch_fasta.join(ch_fai).map { meta, fasta, fai -> [meta, fasta, fai, []] }.first(),
        ''  // index_format: indexed separately by SAMTOOLS_INDEX_MERGE
    )

    // Index the merged file (SAMTOOLS_MERGE does not index inline)
    SAMTOOLS_INDEX_MERGE(SAMTOOLS_MERGE.out.bam.mix(SAMTOOLS_MERGE.out.cram))

    // Combine single-replicate and merged paths into a unified [meta, alignments, index] channel
    ch_single_indexed
        .mix(
            SAMTOOLS_MERGE.out.bam.mix(SAMTOOLS_MERGE.out.cram)
                .join(SAMTOOLS_INDEX_MERGE.out.index)
        )
        .set { ch_index_minimap }
    // ch_index_minimap: [meta, bam, bai]  -- one aligned BAM + index per sample (all replicates merged)

    // Convenience channel used by CRAMINO_POST and other modules that only need the BAM
    ch_index_minimap
        .map { meta, bam, _bai -> [meta, bam] }
        .set { ch_minimap_bam }
    // ch_minimap_bam: [meta, bam]  -- post-alignment BAM (replicates merged)

    ch_index_minimap
        .branch { meta, _bams, _bais ->
                paired: meta.paired_data
                tumor_only: !meta.paired_data
        }
        .set { branched_minimap }

    // branched_minimap.paired:     [meta, bam, bai]  -- tumor and normal samples, one item each, joined downstream
    // branched_minimap.tumor_only: [meta, bam, bai]  -- tumor-only samples (no matched normal)

    branched_minimap.paired
        .set{paired_ch}

    // Split paired samples into tumor and normal streams for joining
    paired_ch
        .branch { meta, _bams, _bais ->
                normal: meta.type == "normal"
                tumor:  meta.type == "tumor"
        }
        .set{branched_paired_ch}
    // branched_paired_ch.normal: [meta, bam, bai]  -- normal samples (meta.type == "normal")
    // branched_paired_ch.tumor:  [meta, bam, bai]  -- tumor samples  (meta.type == "tumor")

    // Tumour/normal pairing key, also used by the SV callers below. Per-BAM fields (type, replicate, kinetics)
    // must stay out of it, or a pair whose BAMs differ in them is never joined.
    def pair_meta_keys = ['id', 'paired_data', 'platform', 'sex', 'fiber', 'clair3_model', 'clairS_model', 'clairSTO_model']

    branched_paired_ch.normal
        .map{ meta, bam, bai -> [meta.subMap(pair_meta_keys), bam, bai] }
        .set{paired_normal_bams}
    // paired_normal_bams: [meta (no type), normal_bam, normal_bai]

    // Join tumor and normal BAMs on meta (type stripped) for somatic calling
    branched_paired_ch.tumor
        .map{ meta, bam, bai -> [meta.subMap(pair_meta_keys), bam, bai] }
        // failOnMismatch: a tumor/normal meta drift must stop the run, not drop the pair
        .join(paired_normal_bams, failOnMismatch: true)
        .set { somatic_smallvar_input }
    // somatic_smallvar_input: [meta, tumor_bam, tumor_bai, normal_bam, normal_bai]

    //
    // MODULE: ASCAT (label: process_high) -- runs before small variant calling; CLAIRSTO_VERDICT_TAG needs its output
    // Input:  [meta, normal_bam, normal_bai, tumor_bam, tumor_bai]  -- NOTE: normal before tumor (ASCAT convention)
    //         normal_bam/bai are [] for tumor-only samples
    //         allele_files, loci_files, gc_file, rt_file  -- ASCAT reference files
    // Output: .png plots, .segments, .purity_ploidy  -- copy number results
    //

    ch_ascat_files = channel.empty()
    ascat_tumoronly_ch = channel.empty()
    ch_ascat_cnvs = channel.empty()
    ch_ecdna_tumor_bam = channel.empty()

    if (!params.skip_ascat) {
        branched_minimap.tumor_only
            .map { meta, bam, bai ->
                def normal_bam = []
                def normal_bai = []
                return [meta.subMap(pair_meta_keys), normal_bam, normal_bai, bam, bai]
            }
            .mix(
                somatic_smallvar_input
                    .map { meta, tumor_bam, tumor_bai, normal_bam, normal_bai ->
                        return [meta, normal_bam, normal_bai, tumor_bam, tumor_bai]
                    }
            )
            .set { ascat_ch }
        // ascat_ch: [meta, normal_bam, normal_bai, tumor_bam, tumor_bai]

        ASCAT (
            ascat_ch,
            params.genome_name,
            allele_files,
            loci_files,
            [],
            [],  // no fasta: the image's ASCAT has no ref.fasta argument; the CRAMs embed their reference
            gc_file,
            rt_file
        )

        ch_versions = ch_versions.mix(ASCAT.out.versions)

        // Purity/ploidy and segments of each tumor-only sample, for Verdict's germline tagging
        ASCAT.out.purityploidy
            .join(ASCAT.out.segments)
            .filter { meta, _purityploidy, _segments -> !meta.paired_data }
            .set { ascat_tumoronly_ch }
        // ascat_tumoronly_ch: [meta, purityploidy, segments]

        // All ASCAT files per sample for the report module, which globs by suffix (metrics.txt: WGD and LOH)
        // Joined per sample; segments_raw is optional, so it arrives as null when absent
        ch_ascat_files = ASCAT.out.purityploidy
            .join(ASCAT.out.metrics)
            .join(ASCAT.out.png)
            .join(ASCAT.out.segments_raw, remainder: true)
            .map { meta, purityploidy, metrics, png, segments_raw -> [meta, [purityploidy, metrics, png, segments_raw ?: []].flatten()] }
        // ch_ascat_files: [meta, [file, file, ...]]

        // CoRAL seeds from ASCAT's total copy number. Built from ascat_ch so the meta
        // key matches ASCAT's output exactly and the joins in ECDNA pair.
        ch_ascat_cnvs = ASCAT.out.cnvs
        // ch_ascat_cnvs: [meta, cnvs_txt]

        ch_ecdna_tumor_bam = ascat_ch
            .map { meta, _normal_bam, _normal_bai, tumor_bam, tumor_bai ->
                return [meta, tumor_bam, tumor_bai]
            }
        // ch_ecdna_tumor_bam: [meta, tumor_bam, tumor_bai]
    }

    // SUBWORKFLOW: TUMORONLY_SMALLVAR
    // Input:  branched_minimap.tumor_only -- [meta, bam, bai]
    //         ascat_tumoronly_ch          -- [meta, purityploidy, segments], empty with --skip_ascat
    // Output: .somatic_vcf  -- [meta, vcf, tbi]  -- somatic SNVs/indels
    //         .germline_vcf -- [meta, vcf, tbi]  -- germline SNVs/indels (ClairS-TO germline output)
    TUMORONLY_SMALLVAR(
        branched_minimap.tumor_only,
        ch_fasta,
        ch_fai,
        clairsto_pon_channel,
        clairsto_cna_channel,
        ds_pon_channel,
        ascat_tumoronly_ch
    )

    // SUBWORKFLOW: PAIRED_SMALLVAR_SOMATIC
    // Input:  somatic_smallvar_input -- [meta, tumor_bam, tumor_bai, normal_bam, normal_bai]
    // Output: .somatic_vcf -- [meta, vcf, tbi]  -- somatic SNVs/indels (ClairS and/or DeepSomatic consensus)
    PAIRED_SMALLVAR_SOMATIC (
        somatic_smallvar_input,
        ch_fasta,
        ch_fai,
        ds_pon_channel
    )

    // SUBWORKFLOW: PAIRED_SMALLVAR_GERMLINE
    // Input:  branched_paired_ch.normal -- [meta, bam, bai]  -- normal sample BAMs only
    //         clair3_models  -- [meta(id=model_name), model_dir or []]
    // Output: .germline_vcf -- [meta, vcf, tbi]  -- germline SNVs/indels (Clair3 and/or DeepVariant consensus)
    PAIRED_SMALLVAR_GERMLINE (
        branched_paired_ch.normal,
        ch_fasta,
        ch_fai,
        clair3_models
    )

    // Merge germline VCFs from paired and tumor-only paths into a single channel
    PAIRED_SMALLVAR_GERMLINE.out.germline_vcf
        .mix(TUMORONLY_SMALLVAR.out.germline_vcf)
        .set{ch_germline_vcf}
    // ch_germline_vcf: [meta, vcf, tbi]  -- germline variants for all samples (paired + tumor-only)

    // Merge somatic VCFs from tumor-only and paired T/N paths into a single channel
    TUMORONLY_SMALLVAR.out.somatic_vcf
        .mix(PAIRED_SMALLVAR_SOMATIC.out.somatic_vcf)
        .set{ch_somatic_vcf}
    // ch_somatic_vcf: [meta, vcf, tbi]  -- somatic variants for all samples

    // SUBWORKFLOW: PHASING_HAPLOTYPING
    // Input:  ch_index_minimap -- [meta, bam, bai]  -- all aligned BAMs (tumor + normal + tumor-only)
    //         ch_germline_vcf  -- [meta, vcf, tbi]  -- germline variants (used to phase reads)
    //         ch_somatic_vcf   -- [meta, vcf, tbi]  -- somatic variants (get phasing transferred)
    //         ch_fasta / ch_fai
    // Output: .phased_germline_vcf    -- [meta, vcf, tbi]  -- phased germline VCF
    //         .phased_somatic_vcf     -- [meta, vcf, tbi]  -- phased somatic VCF
    //         .tumor_normal_hapbams_ch -- [meta, bam, bai] -- haplotagged BAMs (all samples)
    PHASING_HAPLOTYPING (
        ch_index_minimap,
        ch_germline_vcf,
        ch_somatic_vcf,
        ch_fasta,
        ch_fai
    )

    //
    // MODULE: MODKIT_PILEUP (haplotagged BAM with --modkit_phased, merged BAM otherwise)
    //
    if (!params.skip_modkit) {
        ch_modkit_input = params.modkit_phased
            ? PHASING_HAPLOTYPING.out.tumor_normal_hapbams_ch
            : ch_index_minimap
        // ch_modkit_input: [meta, bam, bai]  -- BAM to pile up; meta.type selects the publish directory
        MODKIT_PILEUP(ch_modkit_input, ch_fasta, ch_fai, [[:],[]])

        //
        // SUBWORKFLOW: DMR
        // hp1 vs hp2 methylation; BEDs default only for GRCh38/CHM13, otherwise warn and skip
        if (params.modkit_phased && !params.skip_dmr) {
            if (dmr_cpg_islands_bed && dmr_gencode_gene_bed) {
                DMR (
                    MODKIT_PILEUP.out.bedgz,
                    ch_fasta,
                    ch_fai,
                    file(dmr_cpg_islands_bed, checkIfExists: true),
                    file(dmr_gencode_gene_bed, checkIfExists: true)
                )
                ch_versions = ch_versions.mix(DMR.out.versions)
            }
            else {
                def genome_desc = params.genome ? "--genome '${params.genome}'" : "a custom --fasta with no --genome"
                log.warn(
                    "--modkit_phased is set but DMR is being skipped: --dmr_cpg_islands_bed/" +
                    "--dmr_gencode_gene_bed have no default for ${genome_desc} " +
                    "(only GRCh38/CHM13 ship one). Pass both explicitly to enable DMR calling, " +
                    "or set --skip_dmr to silence this warning."
                )
            }
        }
    }

    // Prepare phased VCFs for VEP: add empty 'extra' list required by ENSEMBLVEP_VEP
    PHASING_HAPLOTYPING.out.phased_somatic_vcf
        .map { meta, vcf, _tbi ->
            def extra = []
            return [meta, vcf, extra]
        }
        .set { somatic_vep }
    // somatic_vep: [meta, vcf, []]  -- phased somatic VCF ready for VEP annotation

    PHASING_HAPLOTYPING.out.phased_germline_vcf
        .map { meta, vcf, _tbi ->
            def extra = []
            return [meta, vcf, extra]
        }
        .set { germline_vep }
    // germline_vep: [meta, vcf, []]  -- phased germline VCF ready for VEP annotation


    whatshap_stats_txt = channel.empty()

    if (!params.skip_qc && !params.skip_whatshapstats) {

        // Drop the empty 'extra' element added for VEP input
        germline_vep
            .map { meta, vcf, _extra ->
                return [meta, vcf] }
            .set { ch_whatshap_stats }
        // ch_whatshap_stats: [meta, vcf]  -- phased germline VCF for phasing QC

        //
        // MODULE: WHATSHAP_STATS (label: process_single)
        // Input:  [meta, vcf]   -- phased VCF (germline)
        //         gtf=true, sample=true, chr_lengths=false
        // Output: .tsv -- [meta, tsv]  -- per-chromosome phasing statistics
        //

        WHATSHAP_STATS (
            ch_whatshap_stats,
            true,
            true,
            false
        )

        whatshap_stats_txt = WHATSHAP_STATS.out.tsv

    }

    ch_somatic_vep_vcf = channel.empty()

    if (!params.skip_vep) {

        //
        // SUBWORKFLOW: PREPARE_VEP_PLUGINS
        // Input:  vep_plugins -- the resolved plugin map from resolveVepPlugins()
        // Output: .extra_files -- plugin .pm and data files to stage, empty when none are configured
        //
        PREPARE_VEP_PLUGINS (
            vep_plugins
        )

        ch_vep_extra_files = PREPARE_VEP_PLUGINS.out.extra_files
        ch_versions = ch_versions.mix(PREPARE_VEP_PLUGINS.out.versions)

        //
        // MODULE: GERMLINE_VEP (ENSEMBLVEP_VEP alias; label: process_medium)
        // Input:  germline_vep -- [meta, vcf, []]  -- phased germline VCF
        //         vep_cache    -- [[:], cache_dir]
        //         ch_fasta     -- [[:], fasta]
        // Output: annotated germline VCF with consequence predictions
        //
        GERMLINE_VEP (
            germline_vep,
            params.vep_genome,
            params.vep_species,
            params.vep_cache_version,
            vep_cache,
            ch_fasta,
            ch_vep_extra_files,
            [[], []],  // gtf: annotate from the cache
            vep_plugins.args,
            vep_custom,
            vep_custom_tbi
        )

        //
        // MODULE: SOMATIC_VEP (ENSEMBLVEP_VEP alias; label: process_medium)
        // Input:  somatic_vep -- [meta, vcf, []]  -- phased somatic VCF
        //         vep_cache   -- [[:], cache_dir]
        //         ch_fasta    -- [[:], fasta]
        // Output: annotated somatic VCF with consequence predictions
        //

        SOMATIC_VEP (
            somatic_vep,
            params.vep_genome,
            params.vep_species,
            params.vep_cache_version,
            vep_cache,
            ch_fasta,
            ch_vep_extra_files,
            [[], []],  // gtf: annotate from the cache
            vep_plugins.args,
            vep_custom,
            vep_custom_tbi
        )

        ch_somatic_vep_vcf = SOMATIC_VEP.out.vcf
    }

    ch_signature_matrices   = channel.empty()
    ch_signature_assignment = channel.empty()

    if (!params.skip_signatures) {

        // SUBWORKFLOW: PREPARE_SIGNATURES -- validates or installs the SigProfilerMatrixGenerator payload, tsb/<sigprofiler_genome>/
        // Output: .volume -- path to the SigProfilerMatrixGenerator volume directory
        PREPARE_SIGNATURES (
            params.sigprofiler_genome,
            params.sigprofiler_genome_url,
            params.sigprofiler_genome_dir,
            params.download_sigprofiler_genome
        )
        ch_versions = ch_versions.mix(PREPARE_SIGNATURES.out.versions)
        sigprofiler_volume = PREPARE_SIGNATURES.out.volume.map { volume -> [[:], volume] }
        // sigprofiler_volume: [[:], volume_dir]  -- empty meta + SigProfilerMatrixGenerator volume

        //
        // MODULE: SIGNATURES_BCFTOOLS_VIEW (BCFTOOLS_VIEW alias; label: process_medium) -- PASS calls only, as plain VCF
        // Input:  PHASING_HAPLOTYPING.out.phased_somatic_vcf -- [meta, vcf, tbi]
        // Output: .vcf -- [meta, vcf]
        //
        SIGNATURES_BCFTOOLS_VIEW (
            PHASING_HAPLOTYPING.out.phased_somatic_vcf,
            [],
            [],
            []
        )

        //
        // MODULE: SIGPROFILER_MATRIXGENERATOR (label: process_medium)
        // Input:  [meta, vcf], [[:], volume], genome name
        // Output: .sbs96 / .dbs78 / .id83 -- [meta, matrix]; .output_dir -- all matrices and plots
        //
        SIGPROFILER_MATRIXGENERATOR (
            SIGNATURES_BCFTOOLS_VIEW.out.vcf,
            sigprofiler_volume,
            params.sigprofiler_genome
        )

        // Each matrix is only written when the sample carries such variants; samples with none are dropped
        SIGPROFILER_MATRIXGENERATOR.out.output_dir
            .join(SIGPROFILER_MATRIXGENERATOR.out.sbs96, remainder: true)
            .join(SIGPROFILER_MATRIXGENERATOR.out.dbs78, remainder: true)
            .join(SIGPROFILER_MATRIXGENERATOR.out.id83, remainder: true)
            .filter { _meta, _output_dir, sbs96, dbs78, id83 -> sbs96 || dbs78 || id83 }
            .map { meta, output_dir, sbs96, dbs78, id83 -> [meta, output_dir, sbs96 ?: [], dbs78 ?: [], id83 ?: []] }
            .set { sigprofiler_matrices }
        // sigprofiler_matrices: [meta, output_dir, sbs96 | [], dbs78 | [], id83 | []]

        //
        // MODULE: SIGPROFILER_ASSIGNMENT (label: process_low) -- fits COSMIC signatures (SBS/DBS per build, ID from GRCh37)
        // Input:  [meta, output_dir, sbs96, dbs78, id83], genome name, COSMIC version
        // Output: per-sample Assignment_Solution directories with activities, per-mutation probabilities, statistics and plots
        //
        SIGPROFILER_ASSIGNMENT (
            sigprofiler_matrices,
            params.sigprofiler_genome,
            params.sigprofiler_cosmic_version
        )

        // For the report: the matrices and each context's activities and fit statistics
        ch_signature_matrices = SIGPROFILER_MATRIXGENERATOR.out.sbs96
            .mix(SIGPROFILER_MATRIXGENERATOR.out.dbs78, SIGPROFILER_MATRIXGENERATOR.out.id83)
        // ch_signature_matrices: [meta, output/<SBS|DBS|ID>/<sample>.<ctx>.all]
        ch_signature_assignment = SIGPROFILER_ASSIGNMENT.out.activities
            .mix(SIGPROFILER_ASSIGNMENT.out.solution_stats)
        // ch_signature_assignment: [meta, [COSMIC_v<ver>/<ctx>/Assignment_Solution/{Activities,Solution_Stats}/*.txt]]
    }

    // SEVERUS input: tumor-only and paired samples with their phased germline VCF; [] normal BAM/BAI = tumor-only mode.
    // Severus, Wakhan and SAVANA read the HP (haplotype) tag per read, so build it from
    // PHASING_HAPLOTYPING's haplotagged BAMs rather than the unphased minimap2 BAMs.
    PHASING_HAPLOTYPING.out.tumor_normal_hapbams_ch
        .branch { meta, _bam, _bai ->
            tumor_only:    !meta.paired_data
            paired_tumor:  meta.paired_data && meta.type == 'tumor'
            paired_normal: meta.paired_data && meta.type == 'normal'
        }
        .set { branched_hapbams }

    branched_hapbams.tumor_only
        .map { meta, bam, bai ->
            def normal_bam = []
            def normal_bai = []
            return [meta.subMap(pair_meta_keys), bam, bai, normal_bam, normal_bai]
        }
        .set { tumoronly_hapbams }

    branched_hapbams.paired_tumor
        .map { meta, bam, bai -> return [meta.subMap(pair_meta_keys), bam, bai] }
        .set { paired_tumor_hapbams }

    branched_hapbams.paired_normal
        .map { meta, bam, bai -> return [meta.subMap(pair_meta_keys), bam, bai] }
        .set { paired_normal_hapbams }

    paired_tumor_hapbams
        .join(paired_normal_hapbams)
        .set { paired_hapbams }
    // paired_hapbams: [meta, tumor_bam, tumor_bai, normal_bam, normal_bai]

    tumoronly_hapbams
        .mix(paired_hapbams)
        // Attach phased germline VCF (used by SEVERUS for phased SV calling)
        .join(PHASING_HAPLOTYPING.out.phased_germline_vcf)
        .set{severus_input}
    // severus_input: [meta, tumor_hapbam, tumor_bai, normal_hapbam, normal_bai, phased_germline_vcf, phased_germline_tbi]
    //   normal_bam/bai are empty lists [] for tumor-only samples

    //
    // MODULE: SEVERUS (label: process_medium)
    // Input:  severus_input -- [meta, tumor_bam, tumor_bai, normal_bam, normal_bai, vcf, tbi]
    //         [[:], bed_file, pon_file]  -- optional target BED and panel-of-normals for SV filtering
    //         [[:], whitelist]  -- optional (--severus_whitelist): regions in which every SV is reported
    // Output: .all_vcf / .somatic_vcf -- [meta, vcf.gz]  -- all and somatic SVs
    //

    SEVERUS (
        severus_input,
        [[:], params.bed_file, params.pon_file],
        [[:], params.severus_whitelist ? file(params.severus_whitelist, checkIfExists: true) : []]
    )

    SEVERUS.out.all_vcf
        .map { meta, vcf ->
            def extra = []
            return [meta, vcf, extra]
        }
        .set { sv_vep }
    // sv_vep: [meta, severus_all_vcf, []]  -- all SVs ready for VEP annotation

    ch_sv_vep_vcf = channel.empty()

    if(!params.skip_vep) {
        //
        // MODULE: SV_VEP (ENSEMBLVEP_VEP alias; label: process_medium)
        // Input:  sv_vep -- [meta, vcf, []]  -- SEVERUS SV VCF
        // Output: annotated SV VCF with consequence predictions
        // No plugin files: missense and splice scores are meaningless on SEVERUS breakends
        //
        SV_VEP (
            sv_vep,
            params.vep_genome,
            params.vep_species,
            params.vep_cache_version,
            vep_cache,
            ch_fasta,
            [],
            [[], []],  // gtf: annotate from the cache
            '',
            vep_custom,
            vep_custom_tbi
        )

        ch_sv_vep_vcf = SV_VEP.out.vcf
    }


    ch_nanoplot_post_txt = channel.empty()
    ch_cramino_post_txt = channel.empty()


    if (!params.skip_qc && !params.skip_cramino) {

        //
        // MODULE: CRAMINO_POST (label: process_medium)
        // Input:  ch_minimap_bam -- [meta, bam]  -- post-alignment coordinate-sorted BAM
        // Output: .arrow -- [meta, arrow_file]  -- alignment statistics in feather format
        //

        CRAMINO_POST ( ch_minimap_bam, ch_fasta )

        ch_cramino_post_txt = CRAMINO_POST.out.txt

        if (!params.skip_nanoplot) {

            //
            // MODULE: NANOPLOT_POST (label: process_low)
            // Input:  CRAMINO_POST.out.arrow -- [meta, arrow_file]
            // Output: HTML/txt QC reports (post-alignment)
            //

            NANOPLOT_POST(CRAMINO_POST.out.arrow)

            ch_nanoplot_post_txt = NANOPLOT_POST.out.txt

        }


    }

    //
    // Module: MOSDEPTH
    //

    ch_mosdepth_global = channel.empty()
    ch_mosdepth_summary = channel.empty()

    if (!params.skip_qc && !params.skip_mosdepth) {

        // MOSDEPTH requires a BED file argument; pass [] to compute genome-wide depth
        ch_index_minimap
            .map { meta, bam, bai -> [meta, bam, bai, []] }
            .set { ch_mosdepth_in }
        // ch_mosdepth_in: [meta, bam, bai, []]  -- [] is the optional BED (empty = genome-wide)

        //
        // MODULE: MOSDEPTH (label: process_medium)
        // Input:  [meta, bam, bai, bed]  -- bed is [] for genome-wide coverage
        //         ch_fasta -- [[:], fasta]  -- used for CRAM decoding (if applicable)
        // Output: .global_txt  -- [meta, txt]  -- global depth summary
        //         .summary_txt -- [meta, txt]  -- per-contig depth summary
        //
        MOSDEPTH (
            ch_mosdepth_in,
            ch_fasta,
            []  // quantize_labels: no --quantize
        )

        ch_mosdepth_global = MOSDEPTH.out.global_txt
        ch_mosdepth_summary = MOSDEPTH.out.summary_txt
    }

    //
    // SUBWORKFLOW: BAM_STATS_SAMTOOLS (nf-core subworkflow)
    // Input:  [meta, bam, bai]  -- aligned BAM with index
    //         ch_fasta          -- [[:], fasta]
    // Output: .stats    -- [meta, txt]  -- samtools stats output
    //         .flagstat -- [meta, txt]  -- samtools flagstat output
    //         .idxstats -- [meta, txt]  -- samtools idxstats output
    //
    ch_bam_stats = channel.empty()
    ch_bam_flagstat = channel.empty()
    ch_bam_idxstats = channel.empty()

    if (!params.skip_qc && !params.skip_bamstats ) {

        BAM_STATS_SAMTOOLS (
            ch_index_minimap, // [meta, bam, bai]
            ch_fasta.combine(ch_fai).map { meta, fasta, _meta_fai, fai -> [meta, fasta, fai] }.first()
        )

        ch_bam_stats = BAM_STATS_SAMTOOLS.out.stats
        ch_bam_flagstat = BAM_STATS_SAMTOOLS.out.flagstat
        ch_bam_idxstats = BAM_STATS_SAMTOOLS.out.idxstats
    }

    //
    // SUBWORKFLOWS: TUMORONLY_SAVANA / PAIRED_SAVANA (SAVANA SV + copy-number calling)
    // Tumor-only runs the combined `savana to`; matched tumor/normal runs `savana run` +
    // `savana classify` + `savana cna` as separate steps (mirrors Severus/small-variant split).
    // CN calls are auto-published per-process (conf/modules.config); somatic_vcf is fed into
    // SV_VEP below, alongside Severus's SVs.
    //

    savana_somatic_vcf          = channel.empty()
    savana_cna                  = channel.empty()
    savana_fitted_purity_ploidy = channel.empty()
    savana_ranked_solutions     = channel.empty()
    savana_no_fit               = channel.empty()
    savana_allele_counts        = channel.empty()
    ch_savana_vep_vcf           = channel.empty()

    if (!params.skip_savana) {
        // SAVANA shares severus_input: haplotagged BAMs with the phased germline VCF
        severus_input
            .branch { meta, _tumor_bam, _tumor_bai, normal_bam, _normal_bai, _phased_vcf, _phased_tbi ->
                tumor_only: !normal_bam
                paired: normal_bam
            }
            .set { branched_savana_input }
        // branched_savana_input.tumor_only / .paired: same 7-tuple shape as severus_input

        branched_savana_input.tumor_only
            .map { meta, tumor_bam, tumor_bai, _normal_bam, _normal_bai, phased_vcf, phased_tbi ->
                return [meta, tumor_bam, tumor_bai, phased_vcf, phased_tbi]
            }
            .set { tumoronly_savana_input }
        // tumoronly_savana_input: [meta, tumor_bam, tumor_bai, phased_vcf, phased_tbi]

        ch_savana_contigs = channel.value([[:], params.savana_contigs ?: []])
        // Tumor-only has no matched germline control, so allele counting uses the bundled 1000g
        // population SNP set instead of a (nonexistent) germline VCF -- see TUMORONLY_SAVANA.
        ch_savana_g1000_vcf = channel.value([[:], params.savana_g1000_vcf ?: []])
        // SAVANA's PacBio classifier has no tumour-only mode, so its PacBio tumour-only calls are filtered against
        // the Severus germline SV panel of normals -- see TUMORONLY_SAVANA
        ch_savana_sv_pon = channel.value([[:], params.savana_pb_pon_filter && params.pon_file ? file(params.pon_file) : []])

        TUMORONLY_SAVANA (
            tumoronly_savana_input,
            ch_fasta,
            ch_fai,
            ch_savana_contigs,
            ch_savana_g1000_vcf,
            ch_savana_sv_pon
        )

        PAIRED_SAVANA (
            branched_savana_input.paired,
            ch_fasta,
            ch_fai,
            ch_savana_contigs
        )

        TUMORONLY_SAVANA.out.somatic_vcf
            .mix(PAIRED_SAVANA.out.somatic_vcf)
            .set { savana_somatic_vcf }
        // savana_somatic_vcf: [meta, vcf]

        // Copy-number products consumed by Padfoot / ReConPlot below. All optional: absent without
        // an SNP source, and cna/fitted_purity_ploidy absent when SAVANA finds no acceptable fit.
        TUMORONLY_SAVANA.out.cn_calls.mix(PAIRED_SAVANA.out.cn_calls).set { savana_cna }
        TUMORONLY_SAVANA.out.fitted_purity_ploidy.mix(PAIRED_SAVANA.out.fitted_purity_ploidy).set { savana_fitted_purity_ploidy }
        TUMORONLY_SAVANA.out.ranked_solutions.mix(PAIRED_SAVANA.out.ranked_solutions).set { savana_ranked_solutions }
        TUMORONLY_SAVANA.out.no_fit.mix(PAIRED_SAVANA.out.no_fit).set { savana_no_fit }
        TUMORONLY_SAVANA.out.allele_counts.mix(PAIRED_SAVANA.out.allele_counts).set { savana_allele_counts }
        // savana_cna: [meta, segmented_absolute_copy_number.tsv]  savana_fitted_purity_ploidy / savana_ranked_solutions: [meta, tsv]
        // savana_no_fit: [meta, No_fit_found_PARAMS.tsv]  -- only for a sample SAVANA found no fit for
        // savana_allele_counts: [meta, allele_counts_hetSNPs.bed]

        if (!params.skip_vep) {
            //
            // MODULE: VEP_SAVANA (ENSEMBLVEP_VEP alias; label: process_medium)
            // Input:  savana_somatic_vcf -- [meta, vcf, []]  -- SAVANA classified somatic SV VCF
            // Output: annotated SV VCF with consequence predictions
            //
            savana_somatic_vcf
                .map { meta, vcf ->
                    def extra = []
                    return [meta, vcf, extra]
                }
                .set { savana_vep }
            // savana_vep: [meta, savana_somatic_vcf, []]  -- SAVANA SVs ready for VEP annotation

            VEP_SAVANA (
                savana_vep,
                params.vep_genome,
                params.vep_species,
                params.vep_cache_version,
                vep_cache,
                ch_fasta,
                [],
                [[], []],  // gtf: annotate from the cache
                '',
                vep_custom,
                vep_custom_tbi
            )

            ch_savana_vep_vcf = VEP_SAVANA.out.vcf
        }
    }

    //
    // MODULE: WAKHAN (label: process_medium) -- haplotype-aware copy number
    // Input:  [meta, tumor_bam, tumor_bai, normal_bam, normal_bai, phased_germline_vcf, severus_all_vcf]
    //         ch_fasta          -- [[:], fasta]
    //         ch_fai            -- [[:], fai]
    //         centromere_bed    -- BED file of centromere coordinates (for assembly anchoring)
    // Output: WAKHAN assembly reports (written to outdir)
    //

    ch_wakhan_ranks         = channel.empty()
    ch_wakhan_solution_dirs = channel.empty()

    if (!params.skip_wakhan) {

        // Attach SEVERUS SV VCF to the severus_input channel (dropping the phased TBI)
        severus_input
            .join(SEVERUS.out.all_vcf)
            .map { meta, tumor_bam, tumor_bai, normal_bam, normal_bai, phased_vcf, _phased_tbi, all_vcf ->
                return [meta, tumor_bam, tumor_bai, normal_bam, normal_bai, phased_vcf, all_vcf]
            }
            .set { wakhan_input }
        // wakhan_input: [meta, tumor_bam, tumor_bai, normal_bam, normal_bai, phased_germline_vcf, severus_all_vcf]
        //   normal_bam/bai are [] for tumor-only samples

        WAKHAN (
            wakhan_input,
            ch_fasta,
            ch_fai,
            file(params.centromere_bed)
        )

        // For the report: the ranked solutions table, and the ranked solution dirs it picks the top-ranked files from
        ch_wakhan_ranks         = WAKHAN.out.solutions_ranks
        ch_wakhan_solution_dirs = WAKHAN.out.solution_dirs
        // ch_wakhan_ranks: [meta, solutions_ranks.tsv]  ch_wakhan_solution_dirs: [meta, [solution_rank_N/, ...]]
    }

    //
    // SUBWORKFLOW: ECDNA -- CoRAL amplicon reconstruction, then AmpliconClassifier
    // Input:  ch_ecdna_tumor_bam -- [meta, tumor_bam, tumor_bai]
    //         ch_ascat_cnvs      -- [meta, cnvs_txt]
    //         ch_fai             -- [[:], fai]
    // Output: .classification -- [meta, tsv]  -- amplicon_classification_profiles.tsv
    //

    ch_ecdna_classification = channel.empty()
    ch_ecdna_ac_files       = channel.empty()
    ch_ecdna_plots          = channel.empty()
    ch_ecdna_seeds          = channel.empty()
    ch_ecdna_summary        = channel.empty()

    if (!params.skip_coral) {
        // The data repo is only fetched when the classifier will actually use it
        ch_aa_data_repo = channel.empty()
        if (!params.skip_ampliconclassifier) {
            PREPARE_AA_DATA_REPO (
                params.aa_data_repo,
                aa_data_repo_url,
                aaDataRepoMd5(aa_data_repo_url)
            )
            ch_aa_data_repo = PREPARE_AA_DATA_REPO.out.data_repo
            ch_versions = ch_versions.mix(PREPARE_AA_DATA_REPO.out.versions)
        }

        ECDNA (
            ch_ecdna_tumor_bam,
            ch_ascat_cnvs,
            ch_fai,
            ch_aa_data_repo,
            params.coral_ref,
            params.ac_ref
        )

        ch_ecdna_classification = ECDNA.out.classification
        // ch_ecdna_classification: [meta, tsv]
        ch_ecdna_ac_files = ECDNA.out.classification.mix(ECDNA.out.gene_list, ECDNA.out.result_table)
        ch_ecdna_plots    = ECDNA.out.plots
        ch_ecdna_seeds    = ECDNA.out.seeds
        ch_ecdna_summary  = ECDNA.out.summary
        // ch_ecdna_ac_files: [meta, tsv]  ch_ecdna_plots: [meta, [pdf/png]]  ch_ecdna_seeds: [meta, bed]
        // ch_ecdna_summary: [meta, <reconstruct|cycles>/<id>_amplicon_summary.txt]
    }

    //
    // SUBWORKFLOW: PADFOOT_ANNOTATION -- Padfoot SV/CNA annotation per caller pair (Severus + Wakhan, SAVANA)
    // Padfoot bundles annotations for hg38 and mm10 only; other genomes need --padfoot_gff and --padfoot_rm
    // (validateInputParameters() warns when this gate is not met).
    //
    def padfoot_genome   = padfootGenome()        // shared with validateSvAnnotationParams(), see the utils subworkflow
    def padfoot_annot_ok = padfootAnnotationOk()
    // Padfoot and ReConPlot ship only inside their containers (validateSvAnnotationParams() warns under conda/mamba)
    def sv_annot_container_ok = workflow.containerEngine != null

    ch_padfoot_files            = channel.empty()
    ch_reconplot_genome_wide    = channel.empty()
    ch_reconplot_per_chromosome = channel.empty()
    ch_reconplot_focus          = channel.empty()
    ch_shatterseek_summary      = channel.empty()

    if (!params.skip_padfoot && padfoot_annot_ok && sv_annot_container_ok) {
        PADFOOT_ANNOTATION (
            SEVERUS.out.somatic_vcf,
            params.skip_wakhan ? channel.empty() : WAKHAN.out.solution_dirs,
            params.skip_wakhan ? channel.empty() : WAKHAN.out.solutions_ranks,
            savana_somatic_vcf,
            savana_cna,
            savana_fitted_purity_ploidy,
            ch_fasta,
            ch_fai,
            [[:], padfoot_genome,
             params.padfoot_gff ? file(params.padfoot_gff, checkIfExists: true) : [],
             params.padfoot_rm  ? file(params.padfoot_rm,  checkIfExists: true) : []]
        )
        ch_versions = ch_versions.mix(PADFOOT_ANNOTATION.out.versions)
        ch_padfoot_files = PADFOOT_ANNOTATION.out.annotated_svs.mix(PADFOOT_ANNOTATION.out.by_gene)
        // ch_padfoot_files: [meta, <pair>/{annotated_svs,by_gene}.tsv]
    }

    //
    // SUBWORKFLOW: RECONPLOT_FIGURES -- ReConPlot figures per CN/SV caller pair (ASCAT + Severus, Wakhan + Severus, SAVANA)
    //
    if (!params.skip_reconplot && sv_annot_container_ok) {
        RECONPLOT_FIGURES (
            SEVERUS.out.somatic_vcf,
            params.skip_ascat  ? channel.empty() : ASCAT.out.segments,
            params.skip_ascat  ? channel.empty() : ASCAT.out.purityploidy,
            params.skip_ascat  ? channel.empty() : ASCAT.out.bafs,
            params.skip_wakhan ? channel.empty() : WAKHAN.out.solution_dirs,
            params.skip_wakhan ? channel.empty() : WAKHAN.out.solutions_ranks,
            savana_cna,
            savana_somatic_vcf,     // SV track: SAVANA writes its somatic BEDPE for ONT only, never with --pb
            savana_fitted_purity_ploidy,
            savana_allele_counts,
            params.reconplot_genome ?: (params.genome == 'CHM13' ? 'T2T' : 'hg38')
        )
        ch_versions = ch_versions.mix(RECONPLOT_FIGURES.out.versions)
        ch_reconplot_genome_wide    = RECONPLOT_FIGURES.out.genome_wide
        ch_reconplot_per_chromosome = RECONPLOT_FIGURES.out.per_chromosome
        ch_reconplot_focus          = RECONPLOT_FIGURES.out.focus
        // ch_reconplot_genome_wide / ch_reconplot_per_chromosome / ch_reconplot_focus: [meta, [<pair>/<panel>/*.{pdf,png}]]
    }

    // ShatterSeek chromothripsis tiers, same CN/SV pairs as ReConPlot
    if (!params.skip_shatterseek && sv_annot_container_ok && shatterseekGenome()) {
        SHATTERSEEK_CHROMOTHRIPSIS(SEVERUS.out.somatic_vcf, params.skip_ascat ? channel.empty() : ASCAT.out.segments,
            params.skip_wakhan ? channel.empty() : WAKHAN.out.solution_dirs, savana_cna, savana_somatic_vcf, shatterseekGenome())
        ch_versions = ch_versions.mix(SHATTERSEEK_CHROMOTHRIPSIS.out.versions)
        ch_shatterseek_summary = SHATTERSEEK_CHROMOTHRIPSIS.out.summary
        // ch_shatterseek_summary: [meta, <pair>/<id>.shatterseek.tsv]
    }

    //
    // MODULE: LRSOMATICREPORT -- per-sample HTML report; all inputs optional, so joins use remainder: true on the tumor id
    //

    if (!params.skip_report) {

        // Report identity: the tumor sample's id plus its meta
        severus_input
            .map { meta, _tumor_bam, _tumor_bai, _normal_bam, _normal_bai, _phased_vcf, _phased_tbi ->
                return [meta.id, meta]
            }
            .set { report_id_meta }
        // report_id_meta: [id, meta]

        // A skipped module leaves an empty leg, and remainder: true then defers every sample to
        // channel close. One [] per sample keeps each leg matched so samples report independently.
        def report_empty_slot = { -> report_id_meta.map { id, _meta -> [id, []] } }

        def report_vep_ch = params.skip_vep
            ? report_empty_slot.call()
            : ch_somatic_vep_vcf.map { meta, vcf -> [meta.id, vcf] }
        // report_vep_ch: [id, vcf]

        def report_sv_vep_ch = params.skip_vep
            ? report_empty_slot.call()
            : ch_sv_vep_vcf.map { meta, vcf -> [meta.id, vcf] }
        // report_sv_vep_ch: [id, vcf]

        SEVERUS.out.somatic_vcf
            .map { meta, vcf -> [meta.id, vcf] }
            .set { report_severus_ch }

        PHASING_HAPLOTYPING.out.phased_somatic_vcf
            .map { meta, vcf, _tbi -> [meta.id, vcf] }
            .set { report_somatic_ch }

        def report_ascat_ch = params.skip_ascat
            ? report_empty_slot.call()
            : ch_ascat_files.map { meta, files -> [meta.id, files] }
        // report_ascat_ch: [id, [files]]

        // One emission per sample and BAM type per tool, none optional: mosdepth 2, cramino 1, samtools 2.
        // Adding another per-sample emission to either mix below must bump the matching count.
        def qc_files_per_bam = params.skip_qc
            ? 0
            : (params.skip_mosdepth ? 0 : 2) + (params.skip_cramino ? 0 : 1) + (params.skip_bamstats ? 0 : 2)
        // WhatsHap stats: one TSV per sample with no meta.type, so it is mixed into the tumour bundle after the filter
        def whatshap_files_per_sample = (params.skip_qc || params.skip_whatshapstats) ? 0 : 1
        def qc_tumor_files_per_sample = qc_files_per_bam + whatshap_files_per_sample

        // Tumor-side QC, keyed by the sample id (= report id)
        // groupKey: emit a sample's bundle on its own files; toString() restores a plain String key
        ch_mosdepth_summary
            .mix(ch_mosdepth_global, ch_cramino_post_txt, ch_bam_stats, ch_bam_flagstat)
            .filter { meta, _f -> meta.type == 'tumor' }
            .mix(whatshap_stats_txt)
            .map { meta, f -> [groupKey(meta.id, qc_tumor_files_per_sample), f] }
            .groupTuple()
            .map { key, files -> [key.toString(), files] }
            .set { report_qc_tumor_grouped }
        // report_qc_tumor_grouped: [id, [qc_file, ...]]

        // Normal-side QC (matched mode): a pair shares meta.id, so already keyed by the report id
        ch_mosdepth_summary
            .mix(ch_mosdepth_global, ch_cramino_post_txt, ch_bam_stats, ch_bam_flagstat)
            .filter { meta, _f -> meta.type == 'normal' }
            .map { meta, f -> [groupKey(meta.id, qc_files_per_bam), f] }
            .groupTuple()
            .map { key, files -> [key.toString(), files] }
            .set { report_qc_normal_grouped }
        // report_qc_normal_grouped: [id, [qc_file, ...]]  -- paired samples only

        def report_qc_tumor_ch = qc_tumor_files_per_sample == 0
            ? report_empty_slot.call()
            : report_qc_tumor_grouped

        // Normal-side QC covers paired samples only; meta.paired_data gives the tumor-only arm
        // its [] up front instead of waiting out channel close for a match that never arrives.
        report_id_meta
            .branch { _id, meta ->
                paired:     meta.paired_data
                tumor_only: true
            }
            .set { report_roster }

        def report_qc_normal_ch = qc_files_per_bam == 0
            ? report_empty_slot.call()
            : report_roster.paired
                .join(report_qc_normal_grouped)
                .map { id, _meta, files -> [id, files] }
                .mix(report_roster.tumor_only.map { id, _meta -> [id, []] })
        // report_qc_normal_ch: [id, [files] | []]  -- full roster

        // Every other file the report reads, as [id, [relpath, file]]; relpath mirrors <outdir>/<id>/ (reportEntries()).
        // Each channel is empty unless its tool ran, so a skipped tool adds nothing.
        def report_leg = { ch, base, depth ->
            ch.flatMap { meta, files -> reportEntries(base, depth, files).collect { entry -> [meta.id, entry] } }
        }
        // A file of the top-ranked Wakhan solution, read through its solution_rank_1 link ([] when absent)
        def report_wakhan_best = { relpath ->
            ch_wakhan_solution_dirs.map { meta, dirs ->
                def best = [dirs].flatten().find { dir -> dir.name == 'solution_rank_1' }
                def f = best ? best.resolve(relpath) : null
                return [meta, f?.exists() ? f : []]
            }
        }
        // PNG figures only: the report embeds images, and the PDFs duplicate them
        def report_png = { ch, pattern -> ch.map { meta, files -> [meta, [files].flatten().findAll { f -> f.name ==~ pattern }] } }
        def report_coral_plots = report_png.call(ch_ecdna_plots, /.*_amplicon.*_(graph|cycles)\.png/)
        // No_fit_found_PARAMS.tsv has no sample prefix; it stays unique because each sample gets its own sample_dir
        def report_savana      = savana_somatic_vcf.mix(savana_cna, savana_fitted_purity_ploidy, savana_ranked_solutions, savana_no_fit)
        def report_reconplot   = report_png.call(ch_reconplot_genome_wide.mix(ch_reconplot_per_chromosome, ch_reconplot_focus), /.*\.png/)

        channel.empty()
            .mix(
                report_leg.call(ch_signature_assignment,                                      'signatures/assignment',     5),
                report_leg.call(ch_signature_matrices,                                        'signatures/matrices',       3),
                report_leg.call(ch_shatterseek_summary,                                       'shatterseek',               2),
                report_leg.call(ch_ecdna_ac_files,                                            'ecdna/amplicon_classifier', 1),
                report_leg.call(report_coral_plots,                                           'ecdna/coral/plots',         1),
                report_leg.call(ch_ecdna_seeds,                                               'ecdna/coral',               1),
                report_leg.call(ch_ecdna_summary,                                             'ecdna/coral',               2),
                report_leg.call(report_savana,                                                'variants/savana',           1),
                report_leg.call(TUMORONLY_SMALLVAR.out.verdict_status,                        'variants/clairsto',         1),
                report_leg.call(ch_savana_vep_vcf,                                            'vep/SVs',                   1),
                report_leg.call(ch_padfoot_files,                                             'padfoot',                   2),
                report_leg.call(report_reconplot,                                             'reconplot',                 3),
                report_leg.call(ch_wakhan_ranks,                                              'wakhan',                    1),
                report_leg.call(report_wakhan_best.call('integer_profile.bed'),               'wakhan',                    2),
                report_leg.call(report_wakhan_best.call('genes/genes_copynumber_states.bed'), 'wakhan',                    3)
            )
            // Optional outputs and errorStrategy 'ignore' leave no per-sample count, so this waits for every leg to close
            .groupTuple()
            .map { id, entries ->
                // Sorted by relpath so the task hash, and with it -resume, does not depend on arrival order
                def sorted = entries.sort(false) { entry -> entry[0] }
                return [id, [sorted.collect { entry -> entry[0] }, sorted.collect { entry -> entry[1] }]]
            }
            .set { report_extra_ch }
        // report_extra_ch: [id, [[relpath, ...], [file, ...]]]  -- samples with no extra file are absent

        // Alignments for the read views: the haplotagged BAMs SEVERUS read, [bam, index] per side ([] when off or tumour-only)
        def report_reads_ch = params.skip_report_read_views
            ? report_id_meta.map { id, _meta -> [id, [[], []]] }
            : severus_input.map { meta, tumor_bam, tumor_bai, normal_bam, normal_bai, _phased_vcf, _phased_tbi ->
                return [meta.id, [[tumor_bam, tumor_bai], normal_bam ? [normal_bam, normal_bai] : []]]
            }
        // report_reads_ch: [id, [[tumor_bam, tumor_bai], [normal_bam, normal_bai] | []]]

        report_id_meta
            .join(report_vep_ch,        remainder: true)
            .join(report_sv_vep_ch,     remainder: true)
            .join(report_severus_ch,    remainder: true)
            .join(report_somatic_ch,    remainder: true)
            .join(report_ascat_ch,      remainder: true)
            .join(report_qc_tumor_ch,   remainder: true)
            .join(report_qc_normal_ch,  remainder: true)
            .join(report_extra_ch,      remainder: true)
            .join(report_reads_ch,      remainder: true)
            // Index-based: a sample missing from severus_input comes out of remainder as a short, meta-less tuple
            .branch { row ->
                reportable: row[1] != null
                no_severus: true
            }
            .set { report_joined }

        report_joined.no_severus
            .map { row -> row[0] }
            .unique()
            .subscribe { id ->
                log.warn "Sample '${id}' never reached SEVERUS (an upstream step was skipped or failed), so it gets no lrsomatic report."
            }

        // row: [id, meta, vep, sv_vep, severus, somatic, ascat, qc_t, qc_n, extra, reads], absent legs null or missing
        report_joined.reportable
            .map { row ->
                def legs  = (2..8).collect { i -> i < row.size() && row[i] != null ? row[i] : [] }
                def extra = row.size() > 9 && row[9] != null ? row[9] : [[], []]
                def reads = row.size() > 10 && row[10] != null ? row[10] : [[], []]
                return [row[1]] + legs + extra + reads  // extra: [extra_relpaths, extra_files]; reads: [tumor, normal]
            }
            .set { report_input_ch }
        // report_input_ch: [meta, vep, sv_vep, severus, somatic, ascat, qc_tumor, qc_normal, extra_relpaths, extra_files, tumor_reads, normal_reads] -- [] for an absent leg

        // Only panel files are staged; builtin names reach the tool through ext.args (conf/modules.config)
        def report_gene_panel_files = reportGenePanelTokens(params.report_gene_panel)
            .findAll { tok -> reportGenePanelIsFile(tok) }
            .collect { tok -> file(tok, checkIfExists: true) }

        // HMF resources in the module's slot order, [] each when the annotation is off (see hmfAnnotationOk()). By
        // default the genome's hosted bundle (HMF_BUNDLE: downloaded once, MD5-checked); the user's own --report_hmf_*
        // resources take over, and a CHM13 run given a GRCh38 bundle lifts it over once (HMF_LIFTOVER)
        def hmf_files = hmfReportFiles()
        def hmf_staged = hmf_files.values().collect { p -> p ? file(p, checkIfExists: true) : [] }
        def hmf_default = hmfDefaultBundle()
        def report_hmf_files = channel.value([[], [], [], [], []])
        if (hmfAnnotationOk() && hmf_default) {
            HMF_BUNDLE (
                channel.value(hmf_default)
            )
            report_hmf_files = HMF_BUNDLE.out.bundle.map { bundle -> hmfHostedFiles(bundle) }.first()
        } else if (hmfAnnotationOk() && hmfNeedsLiftover()) {
            HMF_LIFTOVER (
                hmf_staged,
                file(hmfLiftoverChain(), checkIfExists: true),
                ch_fasta.map { _meta, fasta -> fasta }.combine(ch_fai.map { _meta, fai -> fai })
            )
            report_hmf_files = HMF_LIFTOVER.out.bundle.map { bundle -> hmfLiftedFiles(bundle, hmf_files) }.first()
        } else if (hmfAnnotationOk()) {
            report_hmf_files = channel.value(hmf_staged)
        }

        // The reference the alignments were made against, for the read views (CRAM decoding included)
        def report_reference = params.skip_report_read_views
            ? channel.value([[], []])
            : ch_fasta.join(ch_fai).map { _meta, fasta, fai -> [fasta, fai] }.first()

        LRSOMATICREPORT (
            report_input_ch,
            file("${projectDir}/assets/gene_lists", checkIfExists: true),
            report_gene_panel_files,
            report_hmf_files,
            report_reference
        )
    }

    //
    // Collate software versions from ch_versions (YAML files) and channel.topic("versions") (tuples)
    //
    def topic_versions = channel.topic("versions")
        .distinct()  // deduplicate identical version entries across samples
        .branch { entry ->
            versions_file:  entry instanceof Path   // classic YAML file path
            versions_tuple: true                    // [process, tool, version] tuple
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            // Strip workflow prefix (everything before the last ':') from process name
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)  // group tool versions by process name
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }
    // topic_versions_string: formatted YAML-like string per process, ready to write

    // Merge both version sources and write to versions YAML (consumed by MultiQC)
    softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name:  'lrsomatic_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        ).set { ch_collated_versions }
    // ch_collated_versions: path  -- merged software versions YAML for MultiQC


    //
    // MODULE: MULTIQC (label: process_single)
    // Input:  [[id:'multiqc'], [qc_files...], [config_files...], [logo], [], []]
    // Output: .report -- [meta, html]  -- MultiQC HTML report
    //
    summary_params = paramsSummaryMap(parameters_schema: "nextflow_schema.json")
    // Per-launch values (run name, report timestamp) would make MULTIQC re-run on every -resume
    def mqc_summary_params = summary_params.collectEntries { group, group_params ->
        def kept = group_params.findAll { key, _value -> !(key in ['runName', 'trace_report_suffix']) }
        [group, group == 'Core Nextflow options' ? [sessionId: workflow.sessionId.toString()] + kept : kept]
    }
    ch_workflow_summary = channel.value(paramsSummaryMultiqc(mqc_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(
        ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))

    ch_multiqc_custom_methods_description = params.multiqc_methods_description ?
        file(params.multiqc_methods_description, checkIfExists: true) :
        file("$projectDir/assets/methods_description_template.yml", checkIfExists: true)
    ch_methods_description                = channel.value(
        methodsDescriptionText(ch_multiqc_custom_methods_description))

    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    ch_multiqc_files = ch_multiqc_files.mix(
        ch_methods_description.collectFile(
            name: 'methods_description_mqc.yaml',
            sort: true
        )
    )

    // QC outputs of the optional modules; ifEmpty([]) covers skipped ones
    ch_multiqc_files = ch_multiqc_files.mix(ch_bam_stats.collect{it -> it[1]}.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(ch_bam_flagstat.collect{it -> it[1]}.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(ch_bam_idxstats.collect{it -> it[1]}.ifEmpty([]))

    ch_multiqc_files = ch_multiqc_files.mix(ch_mosdepth_global.collect{it -> it[1]}.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(ch_mosdepth_summary.collect{it -> it[1]}.ifEmpty([]))

    ch_multiqc_files = ch_multiqc_files.mix(ch_nanoplot_pre_txt.collect{it -> it[1]}.ifEmpty([]))
    ch_multiqc_files = ch_multiqc_files.mix(ch_nanoplot_post_txt.collect{it -> it[1]}.ifEmpty([]))

    ch_multiqc_files = ch_multiqc_files.mix(whatshap_stats_txt.collect{it -> it[1]}.ifEmpty([]))

    // Build the final MULTIQC input tuple: all QC files + config files + logo
    MULTIQC (
        ch_multiqc_files
            .collect()
            .map { all_files ->
                // Completion order varies between runs; a fixed order keeps the task cached on -resume
                def files = all_files.sort(false) { a, b -> a.name <=> b.name ?: a.toString() <=> b.toString() }
                def multiqc_config_files = [file("$projectDir/assets/multiqc_config.yml", checkIfExists: true)]
                if (params.multiqc_config) {
                    multiqc_config_files += [file(params.multiqc_config, checkIfExists: true)]
                }
                def multiqc_logo_file = params.multiqc_logo ? [file(params.multiqc_logo, checkIfExists: true)] : []
                // MULTIQC input: [meta, [qc_files], [config_files], [logo], [], []]
                [[id: 'multiqc'], files, multiqc_config_files, multiqc_logo_file, [], []]
            }
    )

    emit:
        multiqc_report = MULTIQC.out.report.map { _meta, report -> report } // channel: /path/to/multiqc_report.html
        versions       = ch_versions                 // channel: [ path(versions.yml) ]



}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
