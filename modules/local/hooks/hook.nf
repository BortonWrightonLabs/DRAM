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
    // polars, click and, from run_user_script.sh, dram_rules (docs/usage.md, Hooks; tests/hooks/add_column.py imports them)
    container { hook.container ?: (workflow.containerEngine in ['singularity', 'apptainer'] ?
        'oras://community.wave.seqera.io/library/python_bokeh_panel_click_pruned:eecc2e59dfa7eb96' :
        'community.wave.seqera.io/library/python_bokeh_panel_click_pruned:4aa7aba4b6411bd4') }

    input:
    val(hook_point)
    val(hook)
    path(script, stageAs: 'hook_script/*')
    path(files, stageAs: 'hook_files/*')
    // group: the genome at after_call, the database at after_search, '' at after_combine and after_refine. in_name: '', or the one file's name in IN.
    tuple val(group), val(in_name), path(inputs, stageAs: 'staged/*')
    // A Hook's needs (HOOKS: needLinks): each file, and where the Hook finds it, e.g. FASTAS/<genome>.fa
    tuple val(links), path(needed, stageAs: 'needs/*')

    output:
    tuple val(group), path('OUT'), emit: out

    script:
    def extra = files instanceof List ? files.join(' ') : files
    def link_needs = [links, needed instanceof List ? needed : [needed]].transpose().collect { link, f ->
        "mkdir -p ${link.tokenize('/')[0]} && ln -s ../${f} ${link}"
    }
    """
    ${linkIn(in_name)}
    ${link_needs.join('\n    ')}
    run_user_script.sh "Hook ${hook.name}" ${script} IN OUT ${extra} ${hook.args ?: ''}
    """
}

// Checks a user script's output against its contract (bin/check_hook.py: hook_point is a Hook
// Point, custom_search or gene_caller) and merges a Hook's extra_annotations.tsv. Runs in DRAM's
// environment, since the script's own container may have no Python.
process CHECK_HOOK {
    tag { "${hook_point}: ${name}${group && group != name ? " (${group})" : ''}" }
    label 'process_single'

    conda "${moduleDir}/../refine/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] ?
        'oras://community.wave.seqera.io/library/python_bokeh_panel_click_pruned:eecc2e59dfa7eb96' :
        'community.wave.seqera.io/library/python_bokeh_panel_click_pruned:4aa7aba4b6411bd4' }"

    input:
    val(hook_point)
    tuple val(name), val(group), val(in_name), path(inputs, stageAs: 'staged/*'), path(out, stageAs: 'OUT')

    output:
    tuple val(group), path('checked/*'), emit: files
    // A Hook's OUT/extras, published as HOOKS/<hook_point>/<name>[/<group>]/ and read by nothing
    path('extras/**'), optional: true, emit: extras

    script:
    def extras = "extras/${hook_point}/${name}${group && group != name ? "/${group}" : ''}"
    """
    export FASTA_COLUMN="${params.CONSTANTS.FASTA_COLUMN}"
    ${linkIn(in_name)}
    mkdir checked
    check_hook.py ${hook_point} ${name} IN OUT checked
    if [ -d OUT/extras ]; then mkdir -p ${extras} && cp -rL OUT/extras/. ${extras}/; fi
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
