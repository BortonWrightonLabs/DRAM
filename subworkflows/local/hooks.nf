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

def hookPoints() { ['after_combine'] }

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
            def extra = hook.keySet() - ['name', 'script', 'files', 'args', 'container', 'conda']
            if (extra) {
                error("Hook ${hook.name}: unknown field(s) ${extra.join(', ')}. Fields: name, script, files, args, container, conda.")
            }
        }
        def repeated = list*.name.countBy { it }.findAll { it.value > 1 }.keySet()
        if (repeated) {
            error("params.hooks.${hook_point}: Hooks share a name: ${repeated.join(', ')}.")
        }
    }
}

workflow HOOKS {
    take:
    hook_point  // val: a Hook Point name
    ch_files    // channel: the Hook Point's files

    main:
    def hooks = hooksAt(hook_point)
    def ch = ch_files
    if (hooks.size() > 0) { ch = SLOT_1(hook_point, hooks[0], ch) }
    if (hooks.size() > 1) { ch = SLOT_2(hook_point, hooks[1], ch) }
    if (hooks.size() > 2) { ch = SLOT_3(hook_point, hooks[2], ch) }
    if (hooks.size() > 3) { ch = SLOT_4(hook_point, hooks[3], ch) }
    if (hooks.size() > 4) { ch = SLOT_5(hook_point, hooks[4], ch) }

    emit:
    files = ch
}
