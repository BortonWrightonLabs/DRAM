// IN: the staged files under their own names, or the one file as in_name.
def linkIn(in_name) {
    "mkdir IN && cd IN && ln -s ../staged/* ${in_name ?: '.'} && cd .."
}

// Runs one user's Hook: `script IN OUT [files...] [args]`. Its own process, so editing the
// Hook reruns only the Hook, and it can name its own container.
process HOOK {
    tag { "${hook_point}: ${hook.name}${group ? " (${group})" : ''}" }
    label 'process_single'

    conda { hook.conda ?: "${moduleDir}/../refine/environment.yml" }
    // The default: DRAM's Refine environment, of which DRAM promises only python3, pandas,
    // polars and click (docs/usage.md, Hooks; tests/hooks/add_column.py imports them)
    container { hook.container ?: (workflow.containerEngine in ['singularity', 'apptainer'] ?
        'oras://community.wave.seqera.io/library/python_bokeh_panel_click_pruned:eecc2e59dfa7eb96' :
        'community.wave.seqera.io/library/python_bokeh_panel_click_pruned:4aa7aba4b6411bd4') }

    input:
    val(hook_point)
    val(hook)
    path(script, stageAs: 'hook_script/*')
    path(files, stageAs: 'hook_files/*')
    // group: the genome at after_call, the database at after_search, '' at after_combine. in_name: '', or the one file's name in IN.
    tuple val(group), val(in_name), path(inputs, stageAs: 'staged/*')

    output:
    tuple val(group), path('OUT'), emit: out

    script:
    def extra = files instanceof List ? files.join(' ') : files
    """
    if [ "\$(head -c 2 ${script})" != '#!' ]; then
        echo "Hook ${hook.name}: ${script.name} must start with a #! line (e.g. #!/usr/bin/env python3), so DRAM can run it." >&2
        exit 1
    fi
    cp ${script} run_hook && chmod +x run_hook
    ${linkIn(in_name)}
    mkdir OUT
    ./run_hook IN OUT ${extra} ${hook.args ?: ''}
    """
}

// Checks a Hook's output against its Hook Point's contract and merges its extra_annotations.tsv.
// Runs in DRAM's environment, since the Hook's own container may have no Python.
process CHECK_HOOK {
    tag { "${hook_point}: ${name}${group ? " (${group})" : ''}" }
    label 'process_single'

    conda "${moduleDir}/../refine/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] ?
        'oras://community.wave.seqera.io/library/python_bokeh_panel_click_pruned:eecc2e59dfa7eb96' :
        'community.wave.seqera.io/library/python_bokeh_panel_click_pruned:4aa7aba4b6411bd4' }"

    input:
    val(hook_point)
    val(name)
    tuple val(group), val(in_name), path(inputs, stageAs: 'staged/*'), path(out, stageAs: 'OUT')

    output:
    tuple val(group), path('checked/*'), emit: files

    script:
    """
    export FASTA_COLUMN="${params.CONSTANTS.FASTA_COLUMN}"
    ${linkIn(in_name)}
    mkdir checked
    check_hook.py ${hook_point} ${name} IN OUT checked
    """
}

// Merges a custom Gene Caller's checked extra_annotations.tsv files, one per call batch, into
// raw-annotations.tsv (docs/usage.md, Your own Gene Caller).
process MERGE_EXTRA_ANNOTATIONS {
    tag { name }
    label 'process_single'

    conda "${moduleDir}/../refine/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] ?
        'oras://community.wave.seqera.io/library/python_bokeh_panel_click_pruned:eecc2e59dfa7eb96' :
        'community.wave.seqera.io/library/python_bokeh_panel_click_pruned:4aa7aba4b6411bd4' }"

    input:
    val(name)
    path(annotations, stageAs: 'IN/raw-annotations.tsv')
    path(extras, stageAs: 'OUT/extra?.tsv')

    output:
    path('checked/raw-annotations.tsv'), emit: annotations

    script:
    """
    export FASTA_COLUMN="${params.CONSTANTS.FASTA_COLUMN}"
    mkdir -p checked OUT
    check_hook.py gene_caller_extra ${name} IN OUT checked
    """
}
