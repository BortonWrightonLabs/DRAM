/*
    Hooks: users' scripts that change the files at a Hook Point (docs/usage.md, Hooks).
    A Nextflow process runs once per workflow, so each Hook Point has hookSlots() slots, run in order.
*/

include { HOOK_SLOT as SLOT_1 } from './hook_slot'
include { HOOK_SLOT as SLOT_2 } from './hook_slot'
include { HOOK_SLOT as SLOT_3 } from './hook_slot'
include { HOOK_SLOT as SLOT_4 } from './hook_slot'
include { HOOK_SLOT as SLOT_5 } from './hook_slot'

// Must match the SLOT_ includes above and the calls in HOOKS below.
def hookSlots() { 5 }

def hookPoints() { ['after_call', 'after_search', 'after_combine', 'after_refine'] }

def hooksAt(hook_point) {
    (params.hooks ?: [:])[hook_point] ?: []
}

// A Hook's or Custom Search's entry (what: 'Hook' or 'Custom Search'): its name, script and
// files, and no fields but these.
def checkScriptEntry(entry, String what, String where, List fields) {
    if (!(entry instanceof Map)) {
        error("${where}: each ${what} must be a map such as [name: 'x', script: '/path/to/x.py'] (got ${entry}).")
    }
    if (!(entry.name ==~ /[a-z0-9_]+/)) {
        error("${where}: each ${what} needs a name of lowercase letters, digits and _ (got '${entry.name}').")
    }
    if (!entry.script || !file(entry.script).exists()) {
        error("${what} ${entry.name}: script '${entry.script}' not found.")
    }
    (entry.files ?: []).each { f ->
        if (!file(f).exists()) {
            error("${what} ${entry.name}: file '${f}' not found.")
        }
    }
    def extra = entry.keySet() - fields
    if (extra) {
        error("${what} ${entry.name} (${where}): unknown field(s) ${extra.join(', ')}. Fields: ${fields.join(', ')}.")
    }
}

// Called with the other option checks before the run starts.
def checkHooks() {
    def hooks = params.hooks ?: [:]
    if (!(hooks instanceof Map)) {
        error("params.hooks must be a map of Hook Point to a list of Hooks, set in a config file (see the usage docs, Hooks).")
    }
    def unknown = hooks.keySet() - hookPoints()
    if (unknown) {
        error("params.hooks: unknown Hook Point(s) ${unknown.join(', ')}. Hook Points: ${hookPoints().join(', ')}.")
    }
    hooks.each { hook_point, list ->
        if (list.size() > hookSlots()) {
            error("params.hooks.${hook_point} has ${list.size()} Hooks; DRAM runs at most ${hookSlots()} at one Hook Point. Combine some into one script whose container has all their dependencies.")
        }
        list.each { hook ->
            checkScriptEntry(hook, 'Hook', "params.hooks.${hook_point}",
                ['name', 'script', 'files', 'args', 'container', 'conda'] +
                (hook_point == 'after_search' ? ['databases'] : []) + (hook_point == 'after_combine' ? ['needs'] : []))
            def needs = hook.needs ?: []
            if (!(needs instanceof List) || needs - ['fastas']) {
                error("Hook ${hook.name}: needs must be a list of what the Hook needs besides IN; DRAM can give it ['fastas'] (got ${hook.needs}).")
            }
            if ('fastas' in needs && !(params.annotate && params.input_fasta)) {
                error("Hook ${hook.name} needs fastas, the contigs DRAM called genes on, so it needs --annotate with --input_fasta; with --annotations or --input_genes DRAM has none.")
            }
            // Which databases are searched is known only once the search is set up; DB_SEARCH checks the names.
            if (hook_point == 'after_search' && !(hook.databases instanceof List && hook.databases)) {
                error("Hook ${hook.name}: an after_search Hook needs databases, a list of the databases whose hits it changes, e.g. databases: ['kofam'].")
            }
        }
        def repeated = list*.name.countBy { it }.findAll { it.value > 1 }.keySet()
        if (repeated) {
            error("params.hooks.${hook_point}: Hooks share a name: ${repeated.join(', ')}.")
        }
    }
}

// The files a Hook gets, one task per group (a genome at after_call, a database at after_search;
// after_refine's files are Refine's folders),
// and the rest, passed by.
// A Hook with no databases gets every group.
def hookInputs(ch_files, hook, hook_point) {
    def split = ch_files.branch { group, _file ->
        hook_input: hook.databases == null || hook.databases.contains(group)
        passed_by: true
    }
    // after_combine's one file reaches the Hook as raw-annotations.tsv, whatever --annotations called it
    def in_name = hook_point == 'after_combine' ? 'raw-annotations.tsv' : ''
    [split.hook_input.groupTuple().map { group, files -> tuple(group, in_name, files) }, split.passed_by]
}

def needsFastas(hook) {
    'fastas' in (hook.needs ?: [])
}

def ungroup(ch) {
    ch.flatMap { group, files -> (files instanceof List ? files : [files]).collect { tuple(group, it) } }
}

workflow HOOKS {
    take:
    hook_point  // val: a Hook Point name
    hooks       // list: its Hooks (at after_search, with databases given as search labels)
    ch_files    // channel: [ val(group), path(file) ]: the Hook Point's files
    fastas      // channel or list: the contigs genes were called on, for Hooks with needs: ['fastas'] ([] elsewhere)

    main:
    def ch = ch_files
    def hook_input, passed_by
    if (hooks.size() > 0) { (hook_input, passed_by) = hookInputs(ch, hooks[0], hook_point); ch = passed_by.mix(ungroup(SLOT_1(hook_point, hooks[0], hook_input, needsFastas(hooks[0]) ? fastas : []))) }
    if (hooks.size() > 1) { (hook_input, passed_by) = hookInputs(ch, hooks[1], hook_point); ch = passed_by.mix(ungroup(SLOT_2(hook_point, hooks[1], hook_input, needsFastas(hooks[1]) ? fastas : []))) }
    if (hooks.size() > 2) { (hook_input, passed_by) = hookInputs(ch, hooks[2], hook_point); ch = passed_by.mix(ungroup(SLOT_3(hook_point, hooks[2], hook_input, needsFastas(hooks[2]) ? fastas : []))) }
    if (hooks.size() > 3) { (hook_input, passed_by) = hookInputs(ch, hooks[3], hook_point); ch = passed_by.mix(ungroup(SLOT_4(hook_point, hooks[3], hook_input, needsFastas(hooks[3]) ? fastas : []))) }
    if (hooks.size() > 4) { (hook_input, passed_by) = hookInputs(ch, hooks[4], hook_point); ch = passed_by.mix(ungroup(SLOT_5(hook_point, hooks[4], hook_input, needsFastas(hooks[4]) ? fastas : []))) }

    emit:
    files = ch  // [ val(group), path(file) ]
}
