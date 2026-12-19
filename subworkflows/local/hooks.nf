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

def hookPoints() { ['after_call', 'after_search', 'after_combine'] }

def hooksAt(hook_point) {
    (params.hooks ?: [:])[hook_point] ?: []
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
            if (!(hook.name ==~ /[a-z0-9_]+/)) {
                error("params.hooks.${hook_point}: each Hook needs a name of lowercase letters, digits and _ (got '${hook.name}').")
            }
            if (!hook.script || !file(hook.script).exists()) {
                error("Hook ${hook.name}: script '${hook.script}' not found.")
            }
            (hook.files ?: []).each { f ->
                if (!file(f).exists()) {
                    error("Hook ${hook.name}: file '${f}' not found.")
                }
            }
            def fields = ['name', 'script', 'files', 'args', 'container', 'conda'] + (hook_point == 'after_search' ? ['databases'] : [])
            def extra = hook.keySet() - fields
            if (extra) {
                error("Hook ${hook.name}: unknown field(s) ${extra.join(', ')}. Fields at ${hook_point}: ${fields.join(', ')}.")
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

// The files a Hook gets, one task per group (a genome at after_call, a database at after_search),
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

def ungroup(ch) {
    ch.flatMap { group, files -> (files instanceof List ? files : [files]).collect { tuple(group, it) } }
}

workflow HOOKS {
    take:
    hook_point  // val: a Hook Point name
    hooks       // list: its Hooks (at after_search, with databases given as search labels)
    ch_files    // channel: [ val(group), path(file) ]: the Hook Point's files

    main:
    def ch = ch_files
    def hook_input, passed_by
    if (hooks.size() > 0) { (hook_input, passed_by) = hookInputs(ch, hooks[0], hook_point); ch = passed_by.mix(ungroup(SLOT_1(hook_point, hooks[0], hook_input))) }
    if (hooks.size() > 1) { (hook_input, passed_by) = hookInputs(ch, hooks[1], hook_point); ch = passed_by.mix(ungroup(SLOT_2(hook_point, hooks[1], hook_input))) }
    if (hooks.size() > 2) { (hook_input, passed_by) = hookInputs(ch, hooks[2], hook_point); ch = passed_by.mix(ungroup(SLOT_3(hook_point, hooks[2], hook_input))) }
    if (hooks.size() > 3) { (hook_input, passed_by) = hookInputs(ch, hooks[3], hook_point); ch = passed_by.mix(ungroup(SLOT_4(hook_point, hooks[3], hook_input))) }
    if (hooks.size() > 4) { (hook_input, passed_by) = hookInputs(ch, hooks[4], hook_point); ch = passed_by.mix(ungroup(SLOT_5(hook_point, hooks[4], hook_input))) }

    emit:
    files = ch  // [ val(group), path(file) ]
}
