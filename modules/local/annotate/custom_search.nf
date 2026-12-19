// A user's own search tool (params.custom_searches): `script IN OUT [files...] [args]` on one
// batch of genomes. IN holds their .faa files; the script writes OUT/<.faa name without .faa>.tsv.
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
    tuple val(search.name), path('IN/*', includeInputs: true), path('OUT'), emit: out

    script:
    def extra = files instanceof List ? files.join(' ') : files
    """
    if [ "\$(head -c 2 ${script})" != '#!' ]; then
        echo "Custom Search ${search.name}: ${script.name} must start with a #! line (e.g. #!/usr/bin/env python3), so DRAM can run it." >&2
        exit 1
    fi
    cp ${script} run_search && chmod +x run_search
    mkdir OUT
    DRAM_CPUS=${task.cpus} ./run_search IN OUT ${extra} ${search.args ?: ''}
    """
}

// Checks a Custom Search's hits and writes them as <genome>___<name>_hits.csv for combine.
// Runs in DRAM's environment, since the search's own container may have no Python.
process CHECK_CUSTOM_SEARCH {
    tag { name }
    label 'process_single'

    conda "${moduleDir}/../refine/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] ?
        'oras://community.wave.seqera.io/library/python_bokeh_panel_click_pruned:eecc2e59dfa7eb96' :
        'community.wave.seqera.io/library/python_bokeh_panel_click_pruned:4aa7aba4b6411bd4' }"

    input:
    tuple val(name), path(query_fastas, stageAs: 'IN/*'), path(out, stageAs: 'OUT')

    output:
    tuple val(name), path('checked/*'), emit: hits

    script:
    """
    mkdir checked
    check_hook.py custom_search ${name} IN OUT checked
    """
}
