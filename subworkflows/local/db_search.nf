//
// Subworkflow with functionality specific to the BortonWrightonLabs/dram pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { GENE_LOCS                                     } from "../../modules/local/annotate/gene_locs.nf"

include { COMBINE_ANNOTATIONS                           } from "../../modules/local/annotate/combine_annotations.nf"


// One workflow alias per database; each wrapper owns batching and size aliases.
include { MMSEQS_SEARCH_WORKFLOW as MMSEQS_MEROPS } from './mmseqs_search_workflow'
include { MMSEQS_SEARCH_WORKFLOW as MMSEQS_VIRAL } from './mmseqs_search_workflow'
include { MMSEQS_SEARCH_WORKFLOW as MMSEQS_CAMPER } from './mmseqs_search_workflow'
include { MMSEQS_SEARCH_WORKFLOW as MMSEQS_METHYL } from './mmseqs_search_workflow'
include { MMSEQS_SEARCH_WORKFLOW as MMSEQS_CANTHYD } from './mmseqs_search_workflow'
include { MMSEQS_SEARCH_WORKFLOW as MMSEQS_KEGG } from './mmseqs_search_workflow'
include { MMSEQS_SEARCH_WORKFLOW as MMSEQS_UNIREF } from './mmseqs_search_workflow'
include { MMSEQS_SEARCH_WORKFLOW as MMSEQS_PFAM } from './mmseqs_search_workflow'
include { MMSEQS_SEARCH_WORKFLOW as MMSEQS_CARD } from './mmseqs_search_workflow'
include { MMSEQS_SEARCH_WORKFLOW as MMSEQS_TCDB } from './mmseqs_search_workflow'

include { MMSEQS_SEARCH_GPU_WORKFLOW as MMSEQS_GPU_MEROPS } from './mmseqs_search_workflow'
include { MMSEQS_SEARCH_GPU_WORKFLOW as MMSEQS_GPU_VIRAL } from './mmseqs_search_workflow'
include { MMSEQS_SEARCH_GPU_WORKFLOW as MMSEQS_GPU_CAMPER } from './mmseqs_search_workflow'
include { MMSEQS_SEARCH_GPU_WORKFLOW as MMSEQS_GPU_METHYL } from './mmseqs_search_workflow'
include { MMSEQS_SEARCH_GPU_WORKFLOW as MMSEQS_GPU_CANTHYD } from './mmseqs_search_workflow'
include { MMSEQS_SEARCH_GPU_WORKFLOW as MMSEQS_GPU_KEGG } from './mmseqs_search_workflow'
include { MMSEQS_SEARCH_GPU_WORKFLOW as MMSEQS_GPU_UNIREF } from './mmseqs_search_workflow'
include { MMSEQS_SEARCH_GPU_WORKFLOW as MMSEQS_GPU_CARD } from './mmseqs_search_workflow'
include { MMSEQS_SEARCH_GPU_WORKFLOW as MMSEQS_GPU_TCDB } from './mmseqs_search_workflow'

include { HMM_SEARCH_WORKFLOW as HMM_KOFAM } from './hmm_search_workflow'
include { HMM_SEARCH_WORKFLOW as HMM_DRAM_DB } from './hmm_search_workflow'
include { HMM_SEARCH_WORKFLOW as HMM_VOG } from './hmm_search_workflow'
include { HMM_SEARCH_WORKFLOW as HMM_CAMPER } from './hmm_search_workflow'
include { HMM_SEARCH_WORKFLOW as HMM_CANTHYD } from './hmm_search_workflow'
include { HMM_SEARCH_WORKFLOW as HMM_SULFUR } from './hmm_search_workflow'
include { HMM_SEARCH_WORKFLOW as HMM_FEGENIE } from './hmm_search_workflow'
include { HMM_SEARCH_WORKFLOW as HMM_METALS } from './hmm_search_workflow'

include { ANTISMASH_ANTISMASH                           } from '../../modules/nf-core/antismash/antismash/main'
include { RGI_MAIN                                      } from '../../modules/nf-core/rgi/main/main'
include { RUNDBCAN_EASYSUBSTRATE                        } from '../../modules/nf-core/rundbcan/easysubstrate/main'
include { RUNDBCAN_CAZYMEANNOTATION                     } from '../../modules/nf-core/rundbcan/cazymeannotation/main'

include {checkDBVersion                                 } from '../../subworkflows/local/utils_pipeline_setup.nf'
include { resourceClass } from './utils_resource_classes.nf'

// The MMseqs2 databases, by the name users type in --anno_dbs and the *_dbs
// options. The GPU flags and the sensitivity-rounds check both read this.
def mmseqsDatabases() {
    ['kegg', 'pfam', 'camper', 'methyl', 'canthyd', 'merops', 'uniref', 'card', 'tcdb', 'viral']
}

// The HMM databases searched with bin/hmm_search.py, by the name users type in --anno_dbs.
// --hmm_strict_filters_dbs is checked against this. dbCAN runs its own search.
def hmmDatabases() {
    ['kofam', 'camper', 'canthyd', 'fegenie', 'sulfur', 'metals', 'dram_db', 'vog']
}

// A comma-separated list of database names, lowercased; empty or 'none' gives [].
def parseDbList(value) {
    (value?.tokenize(',')?.collect { db -> db.trim().toLowerCase() } ?: []).findAll { db -> db && db != 'none' }
}

// Unknown names in the *_dbs options stop the run. Called from PIPELINE_INITIALISATION, before any
// input is read: an error raised once channels are running can be hidden by another one.
def checkSearchDbOptions() {
    [
        ['--mmseqs_sensitivity_rounds_dbs', params.mmseqs_sensitivity_rounds_dbs, mmseqsDatabases()],
        ['--hmm_strict_filters_dbs', params.hmm_strict_filters_dbs, hmmDatabases()],
    ].each { option, value, valid ->
        def unknown = parseDbList(value) - valid
        if (unknown) {
            error("${option}: unknown database(s) ${unknown.join(', ')}. Valid names: ${valid.join(', ')}, or none.")
        }
    }
}

// The MMseqs2 databases this run searches on GPU. Pfam has no GPU database.
def mmseqsGpuDatabases() {
    workflow.profile.contains('gpu') ? mmseqsDatabases() - 'pfam' - parseDbList(params.mmseqs_gpu_exclude_dbs) : []
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO DB_SEARCH
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow DB_SEARCH {
    take:
    ch_gene_locs  // channel: path(gene_locs_tsv) ]
    ch_called_proteins  // channel: [ val(input_fasta name), path(called_proteins file), val(logical bytes) ]
    ch_filtered_fasta  // channel: [ val(input_fasta name), path(filtered_fasta file), val(logical bytes) ]
    ch_gene_gff  // channel: [ val(input_fasta name), path(gene_gff file) ]
    ch_called_genes  // channel: [ val(input_fasta name), path(called_genes file) ]
    default_sheet // Path to dummy sheet
    use_kegg
    use_kofam
    use_dbcan
    use_camper
    use_fegenie
    use_methyl
    use_canthyd
    use_sulfur
    use_pfam
    use_merops
    use_uniref
    use_metals
    use_antismash
    use_rgi
    use_card
    use_tcdb
    use_dram_db
    use_vog
    call
    mapping  // list: the mapping file, or [] for none; attached as Sample Columns

    main:

    DB_CHANNEL_SETUP(
        use_kegg,
        use_kofam,
        use_dbcan,
        use_camper,
        use_fegenie,
        use_methyl,
        use_canthyd,
        use_sulfur,
        use_pfam,
        use_merops,
        use_uniref,
        use_metals,
        use_antismash,
        use_rgi,
        use_card,
        use_tcdb,
        use_dram_db,
        use_vog

    )

    ch_kofam_list = file(params.kofam_list)
    ch_vog_list = file(params.vog_list)
    ch_camper_hmm_list = file(params.camper_hmm_list)
    ch_canthyd_hmm_list = file(params.cant_hyd_hmm_list)
    ch_dram_db_hmm_list = file(params.dram_db_list)
    ch_fegenie_hmm_list = file(params.fegenie_list)


    kegg_name = "kegg"
    dbcan_name = "dbcan"
    kofam_name = "kofam"
    merops_name = "merops"
    viral_name = "viral"
    camper_name = "camper"
    canthyd_name = "cant_hyd"
    fegenie_name = "fegenie"
    sulfur_name = "sulfur"
    methyl_name = "methyl"
    uniref_name = "uniref"
    pfam_name = "pfam"
    vogdb_name = "vogdb"
    metals_name = "metals"
    card_name = "card"
    tcdb_name = "tcdb"
    dram_db_name = "dram_db"
    // CAMPER and CANT-HYD have an MMseqs2 and an HMM search; each needs its own columns.
    camper_mmseqs_label = "camper_mmseqs"
    camper_hmm_label = "camper_hmm"
    canthyd_mmseqs_label = "cant_hyd_mmseqs"
    canthyd_hmm_label = "cant_hyd_hmm"
    // Every search's label, in the order they're set up, so duplicates can be caught below.
    labels_used = []
    labelled = { l -> labels_used << l; l }

    def formattedOutputChannels = channel.of()
    def dbcanOutputChannels = channel.of()
    def rgiOutputChannels = channel.of()
    gpu_dbs = mmseqsGpuDatabases()
    // MM 10: opt-in sensitivity rounds for the listed CPU MMseqs2 searches.
    rounds_dbs = parseDbList(params.mmseqs_sensitivity_rounds_dbs)
    rounds_searched = []
    // Whether a CPU search runs in rounds (flags: ext.sensitivity_rounds_args in
    // conf/modules.config). Records each one, so the rest can be warned about below.
    roundsOn = { name ->
        if (rounds_dbs.contains(name)) { rounds_searched << name }
        rounds_dbs.contains(name)
    }
    // HM 06: opt-in stricter HMMER filters for the listed HMM searches.
    filters_dbs = parseDbList(params.hmm_strict_filters_dbs)
    filters_searched = []
    // Whether an HMM search uses stricter filters (ext.strict_filters_args in
    // conf/modules.config). Records each one, so the rest can be warned about below.
    filtersOn = { name ->
        if (filters_dbs.contains(name)) { filters_searched << name }
        filters_dbs.contains(name)
    }
    use_gpu_kegg = gpu_dbs.contains('kegg')
    use_gpu_camper = gpu_dbs.contains('camper')
    use_gpu_methyl = gpu_dbs.contains('methyl')
    use_gpu_canthyd = gpu_dbs.contains('canthyd')
    use_gpu_merops = gpu_dbs.contains('merops')
    use_gpu_uniref = gpu_dbs.contains('uniref')
    use_gpu_card = gpu_dbs.contains('card')
    use_gpu_tcdb = gpu_dbs.contains('tcdb')
    use_gpu_viral = gpu_dbs.contains('viral')
    // All HMM databases reuse the one logical protein size measured at the
    // CALL/input_genes boundary. The physical MMseqs index is not re-measured.
    ch_hmm_queries = ch_called_proteins
        .join(ch_gene_locs)
        .map { name, proteins, protein_bytes, loci -> tuple(name, proteins, loci, protein_bytes) }
    // MMseqs searches take the same protein FASTAs and index each batch together.
    ch_mmseqs_queries = ch_hmm_queries

    // KEGG annotation
    if (use_kegg) {
        if (use_gpu_kegg) {
            MMSEQS_GPU_KEGG(ch_mmseqs_queries, DB_CHANNEL_SETUP.out.ch_kegg_db, params.bit_score_threshold, params.rbh_bit_score_threshold, default_sheet, kegg_name, labelled.call(kegg_name))
            ch_mmseqs_formatted = MMSEQS_GPU_KEGG.out.mmseqs_search_formatted_out
        } else {
            MMSEQS_KEGG(ch_mmseqs_queries, DB_CHANNEL_SETUP.out.ch_kegg_db, params.bit_score_threshold, params.rbh_bit_score_threshold, default_sheet, kegg_name, labelled.call(kegg_name), roundsOn.call('kegg'))
            ch_mmseqs_formatted = MMSEQS_KEGG.out.mmseqs_search_formatted_out
        }

        formattedOutputChannels = formattedOutputChannels.mix(ch_mmseqs_formatted)
    }
    // KOFAM annotation
    if (use_kofam) {
        HMM_KOFAM(ch_hmm_queries, params.kofam_e_value, DB_CHANNEL_SETUP.out.ch_kofam_db, ch_kofam_list, true, labelled.call(kofam_name), filtersOn.call('kofam'))
        ch_hmm_formatted = HMM_KOFAM.out.formatted_hits
        formattedOutputChannels = formattedOutputChannels.mix(ch_hmm_formatted)
    }
    // PFAM annotation
    if (use_pfam) {
        MMSEQS_PFAM(ch_mmseqs_queries, DB_CHANNEL_SETUP.out.ch_pfam_mmseqs_db, params.bit_score_threshold, params.rbh_bit_score_threshold, default_sheet, pfam_name, labelled.call(pfam_name), false)
        ch_mmseqs_formatted = MMSEQS_PFAM.out.mmseqs_search_formatted_out

        formattedOutputChannels = formattedOutputChannels.mix(ch_mmseqs_formatted)
    }

    // dbCAN3 annotation
    if  (use_dbcan) {
        if (params.save_cgc && call) {
            ch_dbcan_inputs = ch_called_proteins
                .join(ch_gene_gff, by: [0])
                .multiMap { name, called_proteins, protein_bytes, gene_gff ->
                    proteins:
                        tuple([id: name, resource_class: resourceClass(protein_bytes)], called_proteins)

                    gff:
                        tuple([id: name], gene_gff, "prodigal")
                }
            RUNDBCAN_EASYSUBSTRATE(
                ch_dbcan_inputs.proteins,
                ch_dbcan_inputs.gff,
                DB_CHANNEL_SETUP.out.ch_dbcan_db
            )
            dbcanOutputChannels = dbcanOutputChannels.mix(RUNDBCAN_EASYSUBSTRATE.out.dbcanhmm_results)
            dbcanOutputChannels = dbcanOutputChannels.mix(RUNDBCAN_EASYSUBSTRATE.out.dbcansub_results)
        } else {
            if (params.save_cgc && !call) {
                log.warn("dbCAN CGC can only be ran with raw fasta files and not already called genes due to input constraints, failling back to CAZyme Annotation")
            }
            ch_dbcan_inputs = ch_called_proteins
                .multiMap { name, called_proteins, protein_bytes ->
                    proteins:
                        tuple([id: name, resource_class: resourceClass(protein_bytes)], called_proteins)
                }
            RUNDBCAN_CAZYMEANNOTATION(
                ch_dbcan_inputs.proteins,
                DB_CHANNEL_SETUP.out.ch_dbcan_db
            )
            dbcanOutputChannels = dbcanOutputChannels.mix(RUNDBCAN_CAZYMEANNOTATION.out.dbcanhmm_results)
            dbcanOutputChannels = dbcanOutputChannels.mix(RUNDBCAN_CAZYMEANNOTATION.out.dbcansub_results)

        }

    }
    // CAMPER annotation
    if (use_camper) {
        // HMM
        HMM_CAMPER(ch_hmm_queries, params.camper_e_value, DB_CHANNEL_SETUP.out.ch_camper_hmm_db, ch_camper_hmm_list, false, labelled.call(camper_hmm_label), filtersOn.call('camper'))
        ch_hmm_formatted = HMM_CAMPER.out.formatted_hits
        formattedOutputChannels = formattedOutputChannels.mix(ch_hmm_formatted)

        // MMseqs
        if (use_gpu_camper) {
            MMSEQS_GPU_CAMPER(ch_mmseqs_queries, DB_CHANNEL_SETUP.out.ch_camper_mmseqs_db, params.bit_score_threshold, params.rbh_bit_score_threshold, DB_CHANNEL_SETUP.out.ch_camper_mmseqs_list, camper_name, labelled.call(camper_mmseqs_label))
            ch_mmseqs_formatted = MMSEQS_GPU_CAMPER.out.mmseqs_search_formatted_out
        } else {
            MMSEQS_CAMPER(ch_mmseqs_queries, DB_CHANNEL_SETUP.out.ch_camper_mmseqs_db, params.bit_score_threshold, params.rbh_bit_score_threshold, DB_CHANNEL_SETUP.out.ch_camper_mmseqs_list, camper_name, labelled.call(camper_mmseqs_label), roundsOn.call('camper'))
            ch_mmseqs_formatted = MMSEQS_CAMPER.out.mmseqs_search_formatted_out
        }
        formattedOutputChannels = formattedOutputChannels.mix(ch_mmseqs_formatted)
    }
    // FeGenie annotation
    if (use_fegenie) {
        HMM_FEGENIE(ch_hmm_queries, params.fegenie_e_value, DB_CHANNEL_SETUP.out.ch_fegenie_db, ch_fegenie_hmm_list, false, labelled.call(fegenie_name), filtersOn.call('fegenie'))
        ch_hmm_formatted = HMM_FEGENIE.out.formatted_hits
        formattedOutputChannels = formattedOutputChannels.mix(ch_hmm_formatted)
    }
    // Methyl annotation
    if (use_methyl) {
        if (use_gpu_methyl) {
            MMSEQS_GPU_METHYL(ch_mmseqs_queries, DB_CHANNEL_SETUP.out.ch_methyl_db, params.bit_score_threshold, params.rbh_bit_score_threshold, default_sheet, methyl_name, labelled.call(methyl_name))
            ch_mmseqs_formatted = MMSEQS_GPU_METHYL.out.mmseqs_search_formatted_out
        } else {
            MMSEQS_METHYL(ch_mmseqs_queries, DB_CHANNEL_SETUP.out.ch_methyl_db, params.bit_score_threshold, params.rbh_bit_score_threshold, default_sheet, methyl_name, labelled.call(methyl_name), roundsOn.call('methyl'))
            ch_mmseqs_formatted = MMSEQS_METHYL.out.mmseqs_search_formatted_out
        }
        formattedOutputChannels = formattedOutputChannels.mix(ch_mmseqs_formatted)
    }
    // CANT-HYD annotation
    if (use_canthyd) {
        // MMseqs
        if (use_gpu_canthyd) {
            MMSEQS_GPU_CANTHYD(ch_mmseqs_queries, DB_CHANNEL_SETUP.out.ch_canthyd_mmseqs_db, params.bit_score_threshold, params.rbh_bit_score_threshold, DB_CHANNEL_SETUP.out.ch_canthyd_mmseqs_list, canthyd_name, labelled.call(canthyd_mmseqs_label))
            ch_mmseqs_formatted = MMSEQS_GPU_CANTHYD.out.mmseqs_search_formatted_out
        } else {
            MMSEQS_CANTHYD(ch_mmseqs_queries, DB_CHANNEL_SETUP.out.ch_canthyd_mmseqs_db, params.bit_score_threshold, params.rbh_bit_score_threshold, DB_CHANNEL_SETUP.out.ch_canthyd_mmseqs_list, canthyd_name, labelled.call(canthyd_mmseqs_label), roundsOn.call('canthyd'))
            ch_mmseqs_formatted = MMSEQS_CANTHYD.out.mmseqs_search_formatted_out
        }
        formattedOutputChannels = formattedOutputChannels.mix(ch_mmseqs_formatted)

        //HMM
        HMM_CANTHYD(ch_hmm_queries, params.canthyd_e_value, DB_CHANNEL_SETUP.out.ch_canthyd_hmm_db, ch_canthyd_hmm_list, false, labelled.call(canthyd_hmm_label), filtersOn.call('canthyd'))
        ch_hmm_formatted = HMM_CANTHYD.out.formatted_hits
        formattedOutputChannels = formattedOutputChannels.mix(ch_hmm_formatted)
    }
    // Sulfur annotation
    if (use_sulfur) {
        HMM_SULFUR(ch_hmm_queries, params.sulfur_e_value, DB_CHANNEL_SETUP.out.ch_sulfur_db, default_sheet, false, labelled.call(sulfur_name), filtersOn.call('sulfur'))
        ch_hmm_formatted = HMM_SULFUR.out.formatted_hits
        formattedOutputChannels = formattedOutputChannels.mix(ch_hmm_formatted)
    }
    // MEROPS annotation
    if (use_merops) {
        if (use_gpu_merops) {
            MMSEQS_GPU_MEROPS(ch_mmseqs_queries, DB_CHANNEL_SETUP.out.ch_merops_db, params.bit_score_threshold, params.rbh_bit_score_threshold, default_sheet, merops_name, labelled.call(merops_name))
            ch_mmseqs_formatted = MMSEQS_GPU_MEROPS.out.mmseqs_search_formatted_out
        } else {
            MMSEQS_MEROPS(ch_mmseqs_queries, DB_CHANNEL_SETUP.out.ch_merops_db, params.bit_score_threshold, params.rbh_bit_score_threshold, default_sheet, merops_name, labelled.call(merops_name), roundsOn.call('merops'))
            ch_mmseqs_formatted = MMSEQS_MEROPS.out.mmseqs_search_formatted_out
        }

        formattedOutputChannels = formattedOutputChannels.mix(ch_mmseqs_formatted)
    }
    // Uniref annotation
    if (use_uniref) {
        if (use_gpu_uniref) {
            MMSEQS_GPU_UNIREF(ch_mmseqs_queries, DB_CHANNEL_SETUP.out.ch_uniref_db, params.bit_score_threshold, params.rbh_bit_score_threshold, default_sheet, uniref_name, labelled.call(uniref_name))
            ch_mmseqs_formatted = MMSEQS_GPU_UNIREF.out.mmseqs_search_formatted_out
        } else {
            MMSEQS_UNIREF(ch_mmseqs_queries, DB_CHANNEL_SETUP.out.ch_uniref_db, params.bit_score_threshold, params.rbh_bit_score_threshold, default_sheet, uniref_name, labelled.call(uniref_name), roundsOn.call('uniref'))
            ch_mmseqs_formatted = MMSEQS_UNIREF.out.mmseqs_search_formatted_out
        }

        formattedOutputChannels = formattedOutputChannels.mix(ch_mmseqs_formatted)
    }
    // Metals annotation
    if (use_metals) {
        HMM_METALS(ch_hmm_queries, params.metals_e_value, DB_CHANNEL_SETUP.out.ch_metals_db, default_sheet, false, labelled.call(metals_name), filtersOn.call('metals'))
        ch_hmm_formatted = HMM_METALS.out.formatted_hits
        formattedOutputChannels = formattedOutputChannels.mix(ch_hmm_formatted)
    }
    // antiSMASH
    if (use_antismash) {
        if (call) {
            ch_filtered_fasta.ifEmpty{ log.warn("antiSMASH requires raw fasta files, skipping antismash") }
            ch_antismash_inputs = ch_filtered_fasta
                .join(ch_gene_gff, by: [0])
                .multiMap { name, filtered_fasta, _fasta_bytes, gene_gff ->
                    fasta:
                        tuple([id: name], filtered_fasta)

                    gff:
                        gene_gff
                }
            ANTISMASH_ANTISMASH(
                ch_antismash_inputs.fasta,
                DB_CHANNEL_SETUP.out.ch_antismash_db,
                ch_antismash_inputs.gff
            )
        } else {
            log.warn("antiSMASH can only be ran with raw fasta files and not already called genes due to input constraints")
        }
    }
    // RGI with CARD
    if (use_rgi) {
        RGI_MAIN(
            ch_called_genes.map { name, called_genes -> tuple([id: name], called_genes)},
            DB_CHANNEL_SETUP.out.ch_card_db,
            []
        )
        rgiOutputChannels = rgiOutputChannels.mix(RGI_MAIN.out.tsv)
    }
    // CARD annotation
    if (use_card) {
        if (use_gpu_card) {
            MMSEQS_GPU_CARD(ch_mmseqs_queries, DB_CHANNEL_SETUP.out.ch_card_mmseqs_db, params.bit_score_threshold, params.rbh_bit_score_threshold, default_sheet, card_name, labelled.call(card_name))
            ch_mmseqs_formatted = MMSEQS_GPU_CARD.out.mmseqs_search_formatted_out
        } else {
            MMSEQS_CARD(ch_mmseqs_queries, DB_CHANNEL_SETUP.out.ch_card_mmseqs_db, params.bit_score_threshold, params.rbh_bit_score_threshold, default_sheet, card_name, labelled.call(card_name), roundsOn.call('card'))
            ch_mmseqs_formatted = MMSEQS_CARD.out.mmseqs_search_formatted_out
        }
        formattedOutputChannels = formattedOutputChannels.mix(ch_mmseqs_formatted)
    }
    // TCDB annotation
    if (use_tcdb) {
        if (use_gpu_tcdb) {
            MMSEQS_GPU_TCDB(ch_mmseqs_queries, DB_CHANNEL_SETUP.out.ch_tcdb_db, params.bit_score_threshold, params.rbh_bit_score_threshold, default_sheet, tcdb_name, labelled.call(tcdb_name))
            ch_mmseqs_formatted = MMSEQS_GPU_TCDB.out.mmseqs_search_formatted_out
        } else {
            MMSEQS_TCDB(ch_mmseqs_queries, DB_CHANNEL_SETUP.out.ch_tcdb_db, params.bit_score_threshold, params.rbh_bit_score_threshold, default_sheet, tcdb_name, labelled.call(tcdb_name), roundsOn.call('tcdb'))
            ch_mmseqs_formatted = MMSEQS_TCDB.out.mmseqs_search_formatted_out
        }
        formattedOutputChannels = formattedOutputChannels.mix(ch_mmseqs_formatted)
    }
    // DRAM DB annotation
    if (use_dram_db) {
        HMM_DRAM_DB(ch_hmm_queries, "", DB_CHANNEL_SETUP.out.ch_dram_db, ch_dram_db_hmm_list, false, labelled.call(dram_db_name), filtersOn.call('dram_db'))
        ch_hmm_formatted = HMM_DRAM_DB.out.formatted_hits
        formattedOutputChannels = formattedOutputChannels.mix(ch_hmm_formatted)
    }
    // VOGdb annotation
    if (use_vog) {
        HMM_VOG(ch_hmm_queries, params.vog_e_value, DB_CHANNEL_SETUP.out.ch_vogdb_db, default_sheet, false, labelled.call(vogdb_name), filtersOn.call('vog'))
        ch_hmm_formatted = HMM_VOG.out.formatted_hits
        formattedOutputChannels = formattedOutputChannels.mix(ch_hmm_formatted)
    }
    // Viral annotation
    if (params.use_viral) {
        if (use_gpu_viral) {
            MMSEQS_GPU_VIRAL(ch_mmseqs_queries, DB_CHANNEL_SETUP.out.ch_viral_db, params.bit_score_threshold, params.rbh_bit_score_threshold, default_sheet, viral_name, labelled.call(viral_name))
            ch_mmseqs_formatted = MMSEQS_GPU_VIRAL.out.mmseqs_search_formatted_out
        } else {
            MMSEQS_VIRAL(ch_mmseqs_queries, DB_CHANNEL_SETUP.out.ch_viral_db, params.bit_score_threshold, params.rbh_bit_score_threshold, default_sheet, viral_name, labelled.call(viral_name), roundsOn.call('viral'))
            ch_mmseqs_formatted = MMSEQS_VIRAL.out.mmseqs_search_formatted_out
        }

        formattedOutputChannels = formattedOutputChannels.mix(ch_mmseqs_formatted)
    }

    (rounds_dbs - rounds_searched).each { name ->
        def reason = name == 'pfam' ? 'Pfam is a profile search, and rounds were not measured on it'
            : gpu_dbs.contains(name) ? 'it searches on GPU, which has its own prefilter'
            : 'it is not searched in this run (check --anno_dbs)'
        log.warn("--mmseqs_sensitivity_rounds_dbs: ignoring ${name}: ${reason}.")
    }
    // Two searches with one label would write the same columns, and the combine step would keep one at random.
    def repeated_labels = labels_used.countBy { it }.findAll { it.value > 1 }.keySet()
    if (repeated_labels) {
        error("Searches share a label, so their columns would overwrite each other: ${repeated_labels.join(', ')}. Give each search its own label in subworkflows/local/db_search.nf.")
    }
    (filters_dbs - filters_searched).each { name ->
        log.warn("--hmm_strict_filters_dbs: ignoring ${name}: it is not searched in this run (check --anno_dbs).")
    }

    fastas = formattedOutputChannels.map { it[1] }.toList()
    genes = ch_called_proteins.map { it[1] }.toList()
    dbcan_output = dbcanOutputChannels.map { it[1] }.toList()
    rgi_output = rgiOutputChannels.map { it[1] }.toList()
    COMBINE_ANNOTATIONS(
        fastas,
        genes,
        dbcan_output,
        rgi_output,
        mapping
    )
    ch_combined_annotations = COMBINE_ANNOTATIONS.out.combined_annotations_out


    emit:
    ch_combined_annotations  // channel: [ path(combined_annotations_out) ]

}

workflow DB_CHANNEL_SETUP {
    take:
    use_kegg
    use_kofam
    use_dbcan
    use_camper
    use_fegenie
    use_methyl
    use_canthyd
    use_sulfur
    use_pfam
    use_merops
    use_uniref
    use_metals
    use_antismash
    use_rgi
    use_card
    use_tcdb
    use_dram_db
    use_vog


    main:


    gpu_dbs = mmseqsGpuDatabases()
    use_gpu_kegg = gpu_dbs.contains('kegg')
    use_gpu_camper = gpu_dbs.contains('camper')
    use_gpu_methyl = gpu_dbs.contains('methyl')
    use_gpu_canthyd = gpu_dbs.contains('canthyd')
    use_gpu_merops = gpu_dbs.contains('merops')
    use_gpu_uniref = gpu_dbs.contains('uniref')
    use_gpu_card = gpu_dbs.contains('card')
    use_gpu_tcdb = gpu_dbs.contains('tcdb')
    use_gpu_viral = gpu_dbs.contains('viral')
    ch_kegg_db = channel.empty()
    ch_kofam_db = channel.empty()
    ch_dbcan_db = channel.empty()
    ch_camper_hmm_db = channel.empty()
    ch_camper_mmseqs_db = channel.empty()
    ch_camper_mmseqs_list = channel.empty()
    ch_merops_db = channel.empty()
    ch_pfam_mmseqs_db = channel.empty()
    ch_heme_db = channel.empty()
    ch_sulfur_db = channel.empty()
    ch_uniref_db = channel.empty()
    ch_metals_db = channel.empty()
    ch_antismash_db = channel.empty()
    ch_card_db = channel.empty()
    ch_card_mmseqs_db = channel.empty()
    ch_tcdb_db = channel.empty()
    ch_dram_db = channel.empty()
    ch_methyl_db = channel.empty()
    ch_fegenie_db = channel.empty()
    ch_canthyd_hmm_db = channel.empty()
    ch_canthyd_mmseqs_db = channel.empty()
    ch_canthyd_mmseqs_list = channel.empty()
    ch_vogdb_db = channel.empty()
    ch_viral_db = channel.empty()

    if (use_kegg) {
        kegg_db_path = use_gpu_kegg ? params.kegg_gpu_db : params.kegg_db
        ch_kegg_db = file(kegg_db_path).exists() ? file(kegg_db_path) : error("Error: If using --annotate, you must supply prebuilt databases. KEGG ${use_gpu_kegg ? 'gpu' : 'cpu'} database file not found at ${kegg_db_path}")
    }

    if (use_kofam) {
        ch_kofam_db = file(params.kofam_db).exists() ? file(params.kofam_db) : error("Error: If using --annotate, you must supply prebuilt databases. KOFAM database file not found at ${params.kofam_db}")
    }

    if (use_dbcan) {
        ch_dbcan_db = file(params.dbcan_db).exists() ? file(params.dbcan_db) : error("Error: If using --annotate, you must supply prebuilt databases. DBCAN database file not found at ${params.dbcan_db}")
        checkDBVersion(params.dbcan_version_file, params.dbcan_version, "dbcan")
    }

    if (use_camper) {
        ch_camper_hmm_db = file(params.camper_hmm_db).exists() ? file(params.camper_hmm_db) : error("Error: If using --annotate, you must supply prebuilt databases. CAMPER HMM database file not found at ${params.camper_hmm_db}")
        camper_mmseqs_db_path = use_gpu_camper ? params.camper_mmseqs_gpu_db : params.camper_mmseqs_db
        ch_camper_mmseqs_db = file(camper_mmseqs_db_path).exists() ? file(camper_mmseqs_db_path) : error("Error: If using --annotate, you must supply prebuilt databases. CAMPER MMseqs2 ${use_gpu_camper ? 'gpu' : 'cpu'} database file not found at ${camper_mmseqs_db_path}")
        ch_camper_mmseqs_list = file(params.camper_mmseqs_list)
    }

    if (use_merops) {
        merops_db_path = use_gpu_merops ? params.merops_gpu_db : params.merops_db
        ch_merops_db = file(merops_db_path).exists() ? file(merops_db_path) : error("Error: If using --annotate, you must supply prebuilt databases. MEROPS ${use_gpu_merops ? 'gpu' : 'cpu'} database file not found at ${merops_db_path}")
    }

    if (use_pfam) {
        ch_pfam_mmseqs_db = file(params.pfam_mmseq_db).exists() ? file(params.pfam_mmseq_db) : error("Error: If using --annotate, you must supply prebuilt databases. PFAM database file not found at ${params.pfam_mmseq_db}")
    }

    // if (use_heme) {
    //     ch_heme_db = file(params.heme_db).exists() ? file(params.heme_db) : error("Error: If using --annotate, you must supply prebuilt databases. HEME database file not found at ${params.heme_db}")
    // }

    if (use_sulfur) {
        ch_sulfur_db = file(params.sulfur_db).exists() ? file(params.sulfur_db) : error("Error: If using --annotate, you must supply prebuilt databases. SULURR database file not found at ${params.sulfur_db}")
    }

    if (use_uniref) {
        uniref_db_path = use_gpu_uniref ? params.uniref_gpu_db : params.uniref_db
        ch_uniref_db = file(uniref_db_path).exists() ? file(uniref_db_path) : error("Error: If using --annotate, you must supply prebuilt databases. UNIREF ${use_gpu_uniref ? 'gpu' : 'cpu'} database file not found at ${uniref_db_path}")
    }

    if (use_metals) {
        ch_metals_db = file(params.metals_db).exists() ? file(params.metals_db) : error("Error: If using --annotate, you must supply prebuilt databases. METALS database file not found at ${params.metals_db}")
    }

    if (use_antismash) {
        ch_antismash_db = file(params.antismash_db).exists() ? file(params.antismash_db) : error("Error: If using --annotate, you must supply prebuilt databases. antismash database file not found at ${params.antismash_db}")
    }

    if (use_rgi) {
        ch_card_db = file(params.card_db).exists() ? file(params.card_db) : error("Error: If using --annotate, you must supply prebuilt databases. rgi database file not found at ${params.card_db}")
    }

    if (use_card) {
        card_mmseqs_db_path = use_gpu_card ? params.card_gpu_db : params.card_db
        ch_card_mmseqs_db = file(card_mmseqs_db_path).exists() ? file(card_mmseqs_db_path) : error("Error: If using --annotate, you must supply prebuilt databases. CARD MMseqs2 ${use_gpu_card ? 'gpu' : 'cpu'} database file not found at ${card_mmseqs_db_path}")
    }

    if (use_tcdb) {
        tcdb_db_path = use_gpu_tcdb ? params.tcdb_gpu_db : params.tcdb_db
        ch_tcdb_db = file(tcdb_db_path).exists() ? file(tcdb_db_path) : error("Error: If using --annotate, you must supply prebuilt databases. TCDB ${use_gpu_tcdb ? 'gpu' : 'cpu'} database file not found at ${tcdb_db_path}")
    }

    if (use_dram_db) {
        if (!file(params.dram_db).exists()) {
            error("Error: If using --annotate, you must supply prebuilt databases. dram database file not found at ${params.dram_db}")
        }
        // ch_dram_db = [file("${params.dram_db}/dram_db.hmm")]
        // ch_dram_db = [file(params.dram_db)]
        ch_dram_db = file(params.dram_db)
        // ch_dram_db = file(params.dram_db).exists() ? file(params.dram_db) : error("Error: If using --annotate, you must supply prebuilt databases. dram database file not found at ${params.dram_db}")
    }

    if (use_methyl) {
        methyl_db_path = use_gpu_methyl ? params.methyl_gpu_db : params.methyl_db
        ch_methyl_db = file(methyl_db_path).exists() ? file(methyl_db_path) : error("Error: If using --annotate, you must supply prebuilt databases. METHYL ${use_gpu_methyl ? 'gpu' : 'cpu'} database file not found at ${methyl_db_path}")
    }

    if (use_fegenie) {
        ch_fegenie_db = file(params.fegenie_db).exists() ? file(params.fegenie_db) : error("Error: If using --annotate, you must supply prebuilt databases. FEGENIE database file not found at ${params.fegenie_db}")
    }

    if (use_canthyd) {
        ch_canthyd_hmm_db = file(params.canthyd_hmm_db).exists() ? file(params.canthyd_hmm_db) : error("Error: If using --annotate, you must supply prebuilt databases. CANT_HYD HMM database file not found at ${params.canthyd_hmm_db}")
        canthyd_mmseqs_db_path = use_gpu_canthyd ? params.canthyd_mmseqs_gpu_db : params.canthyd_mmseqs_db
        ch_canthyd_mmseqs_db = file(canthyd_mmseqs_db_path).exists() ? file(canthyd_mmseqs_db_path) : error("Error: If using --annotate, you must supply prebuilt databases. CANT_HYD MMseqs ${use_gpu_canthyd ? 'gpu' : 'cpu'} database file not found at ${canthyd_mmseqs_db_path}")
        ch_canthyd_mmseqs_list = file(params.canthyd_mmseqs_list)
    }

    if (use_vog) {
        ch_vogdb_db = file(params.vog_db).exists() ? file(params.vog_db) : error("Error: If using --annotate, you must supply prebuilt databases. VOG database file not found at ${params.vog_db}")
    }

    if (params.use_viral) {
        viral_db_path = use_gpu_viral ? params.viral_gpu_db : params.viral_db
        ch_viral_db = file(viral_db_path).exists() ? file(viral_db_path) : error("Error: If using --annotate, you must supply prebuilt databases. viral ${use_gpu_viral ? 'gpu' : 'cpu'} database file not found at ${viral_db_path}")
    }

    emit:
    ch_kegg_db
    ch_kofam_db
    ch_dbcan_db
    ch_camper_hmm_db
    ch_camper_mmseqs_db
    ch_camper_mmseqs_list
    ch_merops_db
    ch_pfam_mmseqs_db
    ch_heme_db
    ch_sulfur_db
    ch_uniref_db
    ch_metals_db
    ch_antismash_db
    ch_card_db
    ch_card_mmseqs_db
    ch_tcdb_db
    ch_dram_db
    ch_methyl_db
    ch_fegenie_db
    ch_canthyd_hmm_db
    ch_canthyd_mmseqs_db
    ch_canthyd_mmseqs_list
    ch_vogdb_db
    ch_viral_db
}
