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


// Each wrapper owns batching and the size-class processes; every database of a tool runs through one call.
include { MMSEQS_SEARCH_WORKFLOW; MMSEQS_SEARCH_GPU_WORKFLOW } from './mmseqs_search_workflow'
include { HMM_SEARCH_WORKFLOW } from './hmm_search_workflow'

include { ANTISMASH_ANTISMASH                           } from '../../modules/nf-core/antismash/antismash/main'
include { RGI_MAIN                                      } from '../../modules/nf-core/rgi/main/main'
include { RUNDBCAN_EASYSUBSTRATE                        } from '../../modules/nf-core/rundbcan/easysubstrate/main'
include { RUNDBCAN_CAZYMEANNOTATION                     } from '../../modules/nf-core/rundbcan/cazymeannotation/main'

include {checkDBVersion                                 } from '../../subworkflows/local/utils_pipeline_setup.nf'
include { resourceClass } from './utils_resource_classes.nf'
include { HOOKS as AFTER_SEARCH; hooksAt; checkScriptEntry } from './hooks.nf'
include { CUSTOM_SEARCH } from '../../modules/local/annotate/custom_search.nf'
include { CHECK_HOOK as CHECK_CUSTOM_SEARCH } from '../../modules/local/hooks/hook.nf'
include { bucketSearchBatches; batchMaxBytes } from './utils_batches.nf'

// The MMseqs2 databases, by the name users type in --anno_dbs and the *_dbs
// options. The GPU flags and the sensitivity-rounds check both read this.
def mmseqsDatabases() {
    ['kegg', 'camper', 'methyl', 'canthyd', 'merops', 'uniref', 'card', 'tcdb', 'viral']
}

// The HMM databases searched with bin/hmm_search.py, by the name users type in --anno_dbs.
// --hmm_strict_filters_dbs is checked against this. dbCAN runs its own search.
def hmmDatabases() {
    ['kofam', 'pfam', 'camper', 'canthyd', 'fegenie', 'sulfur', 'metals', 'dram_db', 'vog']
}

// A comma-separated list of database names, lowercased; empty or 'none' gives [].
def parseDbList(value) {
    (value?.tokenize(',')?.collect { db -> db.trim().toLowerCase() } ?: []).findAll { db -> db && db != 'none' }
}

// The database at path, or stop the run if it's missing.
def requireDb(path, what) {
    file(path).exists() ? file(path) : error("Error: If using --annotate, you must supply prebuilt databases. ${what} database file not found at ${path}")
}

// The user's own databases from --custom_mmseqs_dbs / --custom_hmm_dbs (tool: 'mmseqs' or 'hmm'),
// as [label, path, sheet]. The label, which names the columns, is the file name:
// /dbs/mydb.mmsdb -> mydb, /dbs/myhmms.hmm -> myhmms, folder /dbs/myhmms/ -> myhmms.
// path: what the search takes (MMseqs2: the folder holding ${label}.mmsdb). sheet: the
// optional ${label}_descriptions.tsv next to the database (inside an HMM folder), or null.
def customDatabases(String tool) {
    def option = "--custom_${tool}_dbs"
    (params["custom_${tool}_dbs".toString()]?.tokenize(',') ?: []).collect { it.trim() }.findAll { it }.collect { path ->
        def db = file(path)
        if (!db.exists()) {
            error("${option}: ${path} not found.")
        }
        def label = tool == 'mmseqs' ? db.name - ~/\.mmsdb$/ : (db.isDirectory() ? db.name : db.name - ~/\.hmm$/)
        if (tool == 'mmseqs' && !db.name.endsWith('.mmsdb')) {
            error("${option}: ${path}: give the database file ending in .mmsdb (e.g. /dbs/mydb.mmsdb).")
        }
        if (tool == 'hmm' && !db.isDirectory() && !db.name.endsWith('.hmm')) {
            error("${option}: ${path}: give a .hmm file or a folder of .hmm files.")
        }
        // The label goes into column and file names and onto command lines.
        if (!(label ==~ /[a-z0-9_]+/)) {
            error("${option}: ${path}: the database is named after its file, '${label}', which may only use lowercase letters, digits and _. Rename the file.")
        }
        def folder = tool == 'hmm' && db.isDirectory() ? db : db.parent
        def sheet = folder.resolve("${label}_descriptions.tsv")
        [label: label, path: tool == 'mmseqs' ? db.parent : db, sheet: sheet.exists() ? sheet : null]
    }
}

// The user's own search tools (docs/usage.md, Your own search tools).
def customSearches() {
    params.custom_searches ?: []
}

// Unknown names in the *_dbs options, and custom databases or searches that can't be run, stop the run.
// Called from PIPELINE_INITIALISATION, before any input is read: an error raised once channels
// are running can be hidden by another one.
def checkSearchDbOptions() {
    def custom_mmseqs = customDatabases('mmseqs')*.label
    def custom_hmm = customDatabases('hmm')*.label
    if (!(customSearches() instanceof List)) {
        error("params.custom_searches must be a list of Custom Searches, set in a config file (see the usage docs, Your own search tools).")
    }
    customSearches().each { search ->
        checkScriptEntry(search, 'Custom Search', 'params.custom_searches', ['name', 'script', 'files', 'args', 'container', 'conda'])
    }
    def searched = customSearches()*.name
    def taken = searched.intersect(mmseqsDatabases() + hmmDatabases() + custom_mmseqs + custom_hmm)
    if (taken) {
        error("Custom Searches can't take the name of a built-in or custom database: ${taken.unique().join(', ')}. Rename the search.")
    }
    def repeated_searches = searched.countBy { it }.findAll { it.value > 1 }.keySet()
    if (repeated_searches) {
        error("Custom Searches share a name, so their columns would overwrite each other: ${repeated_searches.join(', ')}.")
    }
    // Searches branch on built-in names (Pfam's gathering cut-offs, KEGG's and MEROPS' descriptions),
    // so a custom database can't take one, even when the built-in isn't searched.
    def reserved = (custom_mmseqs + custom_hmm).intersect(mmseqsDatabases() + hmmDatabases())
    if (reserved) {
        error("Custom databases can't be named after a built-in database: ${reserved.unique().join(', ')}. Rename the file.")
    }
    def repeated = (custom_mmseqs + custom_hmm).countBy { it }.findAll { it.value > 1 }.keySet()
    if (repeated) {
        error("Custom databases share a file name, so their columns would overwrite each other: ${repeated.join(', ')}. Rename one.")
    }
    [
        ['--mmseqs_sensitivity_rounds_dbs', params.mmseqs_sensitivity_rounds_dbs, mmseqsDatabases() + custom_mmseqs],
        ['--mmseqs_gpu_exclude_dbs', params.mmseqs_gpu_exclude_dbs, mmseqsDatabases() + custom_mmseqs],
        ['--hmm_strict_filters_dbs', params.hmm_strict_filters_dbs, hmmDatabases() + custom_hmm],
    ].each { option, value, valid ->
        def unknown = parseDbList(value) - valid
        if (unknown) {
            error("${option}: unknown database(s) ${unknown.join(', ')}. Valid names: ${valid.join(', ')}, or none.")
        }
    }
}

// The MMseqs2 databases this run searches on GPU.
def mmseqsGpuDatabases() {
    workflow.profile.contains('gpu') ? mmseqsDatabases() + customDatabases('mmseqs')*.label - parseDbList(params.mmseqs_gpu_exclude_dbs) : []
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




    // Every search's [key, label], in the order they're set up: duplicate labels are caught below,
    // and after_search Hooks name databases by either.
    searches = []

    def formattedOutputChannels = channel.of()
    def dbcanOutputChannels = channel.of()
    def rgiOutputChannels = channel.of()
    gpu_dbs = mmseqsGpuDatabases()
    // MM 10: opt-in sensitivity rounds for the listed CPU MMseqs2 searches.
    rounds_dbs = parseDbList(params.mmseqs_sensitivity_rounds_dbs)
    rounds_searched = []
    // HM 06: opt-in stricter HMMER filters for the listed HMM searches.
    filters_dbs = parseDbList(params.hmm_strict_filters_dbs)
    filters_searched = []
    // All HMM databases reuse the one logical protein size measured at the
    // CALL/input_genes boundary. The physical MMseqs index is not re-measured.
    ch_hmm_queries = ch_called_proteins
        .join(ch_gene_locs)
        .map { name, proteins, protein_bytes, loci -> tuple(name, proteins, loci, protein_bytes) }
    // MMseqs searches take the same protein FASTAs and index each batch together.
    ch_mmseqs_queries = ch_hmm_queries

    // One row per database searched; each tool's rows run through one call below.
    // CPU and GPU MMseqs2 rows have the same shape, so a database moves between them by flag.
    mmseqs_rows = []
    mmseqs_gpu_rows = []
    hmm_rows = []
    // key: the name in --anno_dbs and the *_dbs options. label: names the columns.
    // name: the database file (${name}.mmsdb). cpu_path/gpu_path: the params holding its folder.
    addMmseqsRow = { String key, String label, String name, database, descriptions ->
        searches << [key, label]
        def gpu = gpu_dbs.contains(key)
        def rounds = !gpu && rounds_dbs.contains(key)
        if (rounds) { rounds_searched << key }
        (gpu ? mmseqs_gpu_rows : mmseqs_rows) << [label, name, database, descriptions, rounds]
    }
    addMmseqs = { String key, String label, String name, String what, String cpu_path, String gpu_path, descriptions ->
        def gpu = gpu_dbs.contains(key)
        def path = gpu ? params[gpu_path] : params[cpu_path]
        addMmseqsRow.call(key, label, name, requireDb(path, "${what}${gpu_path ? (gpu ? ' gpu' : ' cpu') : ''}"), descriptions)
        checkDBVersion(key, path)
    }
    // key: the name in --anno_dbs and --hmm_strict_filters_dbs. label: names the columns.
    // extra_columns: publish hmm_info's other columns. Off for the built-in databases, whose sheets carry
    // columns nobody asked for (KEGG's ko_list has eight); a user's own sheet holds what they want.
    addHmm = { String key, String label, String what, String path, hmm_info, e_value, boolean ec_from_info, boolean extra_columns = false ->
        searches << [key, label]
        def strict = filters_dbs.contains(key)
        if (strict) { filters_searched << key }
        hmm_rows << [label, requireDb(path, what), hmm_info, e_value, ec_from_info, strict, extra_columns]
        checkDBVersion(key, path)
    }

    if (use_kegg)    { addMmseqs.call('kegg', 'kegg', 'kegg', 'KEGG', 'kegg_db', 'kegg_gpu_db', default_sheet) }
    if (use_kofam)   { addHmm.call('kofam', 'kofam', 'KOFAM', params.kofam_db, file(params.kofam_list), params.kofam_e_value, true) }
    if (use_pfam) {
        // optional: Pfam's family descriptions (accession, description); without it, the profiles' own
        def pfam_sheet = file("${params.pfam_db}/pfam_descriptions.tsv")
        // Pfam's gathering cut-offs decide its hits (hmmsearch.nf), so no E-value
        addHmm.call('pfam', 'pfam', 'PFAM', params.pfam_db, pfam_sheet.exists() ? pfam_sheet : default_sheet, '', false)
    }
    // CAMPER and CANT-HYD have an MMseqs2 and an HMM search; each needs its own columns.
    if (use_camper) {
        addHmm.call('camper', 'camper_hmm', 'CAMPER HMM', params.camper_hmm_db, file(params.camper_hmm_list), params.camper_e_value, false)
        addMmseqs.call('camper', 'camper_mmseqs', 'camper', 'CAMPER MMseqs2', 'camper_mmseqs_db', 'camper_mmseqs_gpu_db', file(params.camper_mmseqs_list))
    }
    if (use_fegenie) { addHmm.call('fegenie', 'fegenie', 'FEGENIE', params.fegenie_db, file(params.fegenie_list), params.fegenie_e_value, false) }
    if (use_methyl)  { addMmseqs.call('methyl', 'methyl', 'methyl', 'METHYL', 'methyl_db', 'methyl_gpu_db', default_sheet) }
    if (use_canthyd) {
        addMmseqs.call('canthyd', 'cant_hyd_mmseqs', 'cant_hyd', 'CANT_HYD MMseqs', 'canthyd_mmseqs_db', 'canthyd_mmseqs_gpu_db', file(params.canthyd_mmseqs_list))
        addHmm.call('canthyd', 'cant_hyd_hmm', 'CANT_HYD HMM', params.canthyd_hmm_db, file(params.cant_hyd_hmm_list), params.canthyd_e_value, false)
    }
    if (use_sulfur)  { addHmm.call('sulfur', 'sulfur', 'SULFUR', params.sulfur_db, default_sheet, params.sulfur_e_value, false) }
    if (use_merops)  { addMmseqs.call('merops', 'merops', 'merops', 'MEROPS', 'merops_db', 'merops_gpu_db', default_sheet) }
    if (use_uniref)  { addMmseqs.call('uniref', 'uniref', 'uniref', 'UNIREF', 'uniref_db', 'uniref_gpu_db', default_sheet) }
    if (use_metals)  { addHmm.call('metals', 'metals', 'METALS', params.metals_db, default_sheet, params.metals_e_value, false) }
    if (use_card)    { addMmseqs.call('card', 'card', 'card', 'CARD MMseqs2', 'card_db', 'card_gpu_db', default_sheet) }
    if (use_tcdb)    { addMmseqs.call('tcdb', 'tcdb', 'tcdb', 'TCDB', 'tcdb_db', 'tcdb_gpu_db', default_sheet) }
    // DRAM DB's scores sheet holds each profile's cut-off, so no E-value.
    if (use_dram_db) { addHmm.call('dram_db', 'dram_db', 'dram', params.dram_db, file(params.dram_db_list), '', false) }
    if (use_vog) {
        // optional: VOGdb's functional descriptions; older database folders lack the file
        def vog_sheet = file(params.vog_list)
        addHmm.call('vog', 'vogdb', 'VOG', params.vog_db, vog_sheet.exists() ? vog_sheet : default_sheet, params.vog_e_value, false)
    }
    if (params.use_viral) { addMmseqs.call('viral', 'viral', 'viral', 'viral', 'viral_db', 'viral_gpu_db', default_sheet) }
    // The user's own databases: named after their files, and checked in checkSearchDbOptions().
    customDatabases('mmseqs').each { db ->
        log.info("Custom MMseqs2 database ${db.label}: ${db.path}/${db.label}.mmsdb; descriptions: ${db.sheet ?: 'none'}")
        addMmseqsRow.call(db.label, db.label, db.label, db.path, db.sheet ?: default_sheet)
    }
    customDatabases('hmm').each { db ->
        log.info("Custom HMM database ${db.label}: ${db.path}; descriptions: ${db.sheet ?: 'none'}")
        addHmm.call(db.label, db.label, 'custom HMM', db.path.toString(), db.sheet ?: default_sheet, params.custom_hmm_e_value, false, true)
    }

    // Custom Searches: the user's own tools, on the same gene batches as the built-in searches.
    customSearches().each { search -> searches << [search.name, search.name] }

    // after_search Hooks get the hits of the searches they name, by --anno_dbs name or column label.
    after_search_hooks = hooksAt('after_search').collect { hook ->
        def labels = hook.databases.collectMany { name ->
            def matched = searches.findAll { key, label -> name in [key, label] }.collect { it[1] }
            if (!matched) {
                def searched = searches.collect { key, label -> key == label ? label : "${key} (${label})" }.unique()
                error("Hook ${hook.name}: database '${name}' is not searched in this run. Searched: ${searched.join(', ') ?: 'none'}.")
            }
            matched
        }
        hook + [databases: labels.unique()]
    }

    if (mmseqs_rows) {
        MMSEQS_SEARCH_WORKFLOW(ch_mmseqs_queries, channel.fromList(mmseqs_rows), params.bit_score_threshold, params.rbh_bit_score_threshold)
        formattedOutputChannels = formattedOutputChannels.mix(MMSEQS_SEARCH_WORKFLOW.out.mmseqs_search_formatted_out)
    }
    if (mmseqs_gpu_rows) {
        MMSEQS_SEARCH_GPU_WORKFLOW(ch_mmseqs_queries, channel.fromList(mmseqs_gpu_rows), params.bit_score_threshold, params.rbh_bit_score_threshold)
        formattedOutputChannels = formattedOutputChannels.mix(MMSEQS_SEARCH_GPU_WORKFLOW.out.mmseqs_search_formatted_out)
    }
    if (hmm_rows) {
        HMM_SEARCH_WORKFLOW(ch_hmm_queries, channel.fromList(hmm_rows))
        formattedOutputChannels = formattedOutputChannels.mix(HMM_SEARCH_WORKFLOW.out.formatted_hits)
    }

    if (customSearches()) {
        // shortcut: one process for every size class; set resources with withName: CUSTOM_SEARCH
        def buckets = bucketSearchBatches(ch_hmm_queries, params.search_batch_size as int, batchMaxBytes(params.search_batch_max_size))
        def rows = channel.fromList(customSearches().collect { search ->
            tuple(search, file(search.script), (search.files ?: []).collect { file(it) })
        })
        CUSTOM_SEARCH(buckets.small.mix(buckets.medium, buckets.large)
            .map { _class, names, proteins, _locs -> tuple(names, proteins) }
            .combine(rows))
        CHECK_CUSTOM_SEARCH('custom_search', CUSTOM_SEARCH.out.out)
        formattedOutputChannels = formattedOutputChannels.mix(CHECK_CUSTOM_SEARCH.out.files
            .flatMap { name, files -> (files instanceof List ? files : [files]).collect { tuple(null, name, it) } })
    }

    // dbCAN3 annotation
    if  (use_dbcan) {
        ch_dbcan_db = requireDb(params.dbcan_db, 'DBCAN')
        checkDBVersion('dbcan', params.dbcan_db)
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
                ch_dbcan_db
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
                ch_dbcan_db
            )
            dbcanOutputChannels = dbcanOutputChannels.mix(RUNDBCAN_CAZYMEANNOTATION.out.dbcanhmm_results)
            dbcanOutputChannels = dbcanOutputChannels.mix(RUNDBCAN_CAZYMEANNOTATION.out.dbcansub_results)

        }

    }
    // antiSMASH
    if (use_antismash) {
        ch_antismash_db = requireDb(params.antismash_db, 'antismash')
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
                ch_antismash_db,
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
            requireDb(params.card_db, 'rgi'),
            []
        )
        rgiOutputChannels = rgiOutputChannels.mix(RGI_MAIN.out.tsv)
    }

    (rounds_dbs - rounds_searched).each { name ->
        def reason = gpu_dbs.contains(name) ? 'it searches on GPU, which has its own prefilter'
            : 'it is not searched in this run (check --anno_dbs)'
        log.warn("--mmseqs_sensitivity_rounds_dbs: ignoring ${name}: ${reason}.")
    }
    // Two searches with one label would write the same columns, and the combine step would keep one at random.
    def repeated_labels = searches.collect { it[1] }.countBy { it }.findAll { it.value > 1 }.keySet()
    if (repeated_labels) {
        error("Searches share a label, so their columns would overwrite each other: ${repeated_labels.join(', ')}. Give each search its own label in subworkflows/local/db_search.nf.")
    }
    (filters_dbs - filters_searched).each { name ->
        log.warn("--hmm_strict_filters_dbs: ignoring ${name}: it is not searched in this run (check --anno_dbs).")
    }

    // Grouped by database label for after_search Hooks
    AFTER_SEARCH('after_search', after_search_hooks, formattedOutputChannels.map { _name, label, file -> tuple(label, file) }, [:])
    fastas = AFTER_SEARCH.out.files.map { it[1] }.toList()
    genes = ch_called_proteins.map { it[1] }.toList()
    dbcan_output = dbcanOutputChannels.map { it[1] }.toList()
    rgi_output = rgiOutputChannels.map { it[1] }.toList()
    COMBINE_ANNOTATIONS(
        fastas,
        genes,
        dbcan_output,
        rgi_output,
        mapping,
        ch_filtered_fasta.map { it[1] }.toList()
    )
    ch_combined_annotations = COMBINE_ANNOTATIONS.out.combined_annotations_out


    emit:
    ch_combined_annotations  // channel: [ path(combined_annotations_out) ]

}
