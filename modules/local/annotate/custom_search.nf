// A user's own search tool (params.custom_searches): `script IN OUT [files...] [args]` on one
// batch of genomes. IN holds their .faa files; the script writes OUT/<.faa name without .faa>.tsv,
// which CHECK_HOOK (as CHECK_CUSTOM_SEARCH) checks and turns into combine's hits files.
process CUSTOM_SEARCH {
    tag { "${search.name}: ${sample_names.join(',')}" }
    label 'process_medium'

    conda { search.conda ?: "${moduleDir}/../refine/environment.yml" }
    // The default: DRAM's Refine environment, as for Hooks (docs/usage.md, Hooks)
    container { search.container ?: (workflow.containerEngine in ['singularity', 'apptainer'] ?
        'oras://community.wave.seqera.io/library/python_bokeh_panel_click_pruned:eecc2e59dfa7eb96' :
        'community.wave.seqera.io/library/python_bokeh_panel_click_pruned:4aa7aba4b6411bd4') }

    input:
    tuple val(sample_names), path(query_fastas, stageAs: 'IN/*', arity: '1..*'),
        val(search), path(script, stageAs: 'search_script/*'), path(files, stageAs: 'search_files/*')

    output:
    // CHECK_HOOK's input: the name, the group (the name again), no single in_name, IN, OUT
    tuple val(search.name), val(search.name), val(''), path('IN/*', includeInputs: true), path('OUT'), emit: out

    script:
    def extra = files instanceof List ? files.join(' ') : files
    """
    DRAM_CPUS=${task.cpus} run_user_script.sh "Custom Search ${search.name}" ${script} IN OUT ${extra} ${search.args ?: ''}
    """
}
