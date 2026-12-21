process HMM_SEARCH {
    label 'process_hmm_search'
    label 'process_array'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] ?
        'oras://community.wave.seqera.io/library/python_pandas_hmmer_mmseqs2_pruned:c0498052314d37a1' :
        'community.wave.seqera.io/library/python_pandas_hmmer_mmseqs2_pruned:5fe0d246aae33875' }"

    tag { "${db_label}: ${sample_names.join(',')}" }

    input:
    tuple val(resource_class), val(sample_names),
        path(query_fastas, stageAs: 'queries/query??.faa', arity: '1..*'),
        path(gene_locations, stageAs: 'locations/genes??.tsv', arity: '1..*'),
        // One database's row (hmmRow() in subworkflows/local/db_search.nf):
        val(db_label),  // names the output files and columns (${db_label}_id, ...)
        path(database_loc),
        path(hmm_info_path),
        val(e_value),
        val(ec_from_info),
        val(strict_filters),  // search with task.ext.strict_filters_args (stricter HMMER filters)
        val(extra_columns),  // publish hmm_info_path's other columns, as ${db_label}_<column>
        val(target)  // searchTarget(): sizes CPUs, memory and time in conf/base.config

    output:
    tuple val(sample_names), val(db_label), path("*___formatted_${db_label}_hits.csv"), emit: formatted_hits, optional: true

    script:
    def args = task.ext.args ?: ""
    def ec_flag = ec_from_info ? "--ec_from_info" : ""
    // A config can set the cut-off per database: ext.e_value = { db_label == ... } (docs/usage.md)
    def cutoff = task.ext.e_value ?: e_value
    // Each profile's own gathering cut-offs, as Pfam and InterPro report them, instead of the E-value:
    // always for Pfam, and for any database a config names with ext.cut_ga (docs/usage.md)
    def gathering = db_label == 'pfam' || task.ext.cut_ga
    def cutoff_flag = gathering ? "--cut_ga" : cutoff ? "--e_value ${cutoff}" : ""
    // A config can turn a database's extra columns on or off: ext.extra_columns (docs/usage.md)
    def extras = task.ext.extra_columns != null ? task.ext.extra_columns : extra_columns
    def filter_args = strict_filters ? task.ext.strict_filters_args : ''
    if (strict_filters && !filter_args) {
        error("--hmm_strict_filters_dbs lists ${db_label}, but ext.strict_filters_args is empty for its search (see conf/modules.config)")
    }

    sample_names.withIndex().collect { input_fasta, index ->
        def fasta = query_fastas[index]
        def prodigal_locs_tsv = gene_locations[index]
        """
    hmm_search.py \\
        --hmm  ${database_loc} \\
        --input_file ${fasta} \\
        ${cutoff_flag} ${filter_args} ${args} \\
        --output_file ${input_fasta}_hmmsearch.out \\
        --descriptions_file ${input_fasta}_profile_descriptions.tsv \\
        --cpus ${task.cpus}

    hmm_parser.py \\
        --hmm_domtbl ${input_fasta}_hmmsearch.out \\
        --hmm_info_path ${hmm_info_path} \\
        --profile_descriptions ${input_fasta}_profile_descriptions.tsv \\
        ${ec_flag} ${gathering ? '--cut_ga' : ''} ${extras ? '--extra_columns' : ''} \\
        --gene_locs ${prodigal_locs_tsv} \\
        --db_name ${db_label} \\
        --output "${input_fasta}___formatted_${db_label}_hits.csv"
        """
    }.join('\n')
}
