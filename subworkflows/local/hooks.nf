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

// What a Hook may need besides IN (needs: [...]): files DRAM publishes anyway, in their published
// format, so offering them promises nothing new.
// assets/hook_needs.tsv says what each need is and when a run has it: the params it needs all of, and
// one of. docs/usage.md shows that file as is, so the docs and this check can't disagree.
def hookNeeds() {
    def plain = { String cell -> cell.replace('`', '') }
    def flags = { String cell -> plain(cell ?: '').tokenize() }
    def rows = file("${projectDir}/assets/hook_needs.tsv").splitCsv(sep: '\t', header: true)
    rows.collectEntries { row ->
        def all_of = flags(row['The run needs all of'])
        def one_of = flags(row['and one of'])
        def unknown = (all_of + one_of).findAll { !params.containsKey(it - '--') }
        if (unknown) {
            error("assets/hook_needs.tsv: need ${plain(row.Need)} names ${unknown.join(', ')}, which are not DRAM params.")
        }
        def words = all_of.join(' and ') + (one_of ? " and one of ${one_of.join(', ')}" : '')
        [(plain(row.Need)): [
            folder: plain(row.Folder),
            run_needs: words,
            when: { all_of.every { params[it - '--'] } && (!one_of || one_of.any { params[it - '--'] }) },
        ]]
    }
}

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
    hookNeeds()  // fails if assets/hook_needs.tsv names a param DRAM doesn't have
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
                (hook_point == 'after_search' ? ['databases'] : []) + (hook_point in ['after_combine', 'after_refine'] ? ['needs'] : []))
            def needs = hook.needs ?: []
            if (!(needs instanceof List) || needs - hookNeeds().keySet()) {
                error("Hook ${hook.name}: needs must be a list of what the Hook needs besides IN, from ${hookNeeds().keySet().join(', ')} (got ${hook.needs}).")
            }
            needs.each { need ->
                if (!hookNeeds()[need].when()) {
                    error("Hook ${hook.name} needs ${need}, which a run has only with ${hookNeeds()[need].run_needs}.")
                }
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

// A Hook's needs as one [ links, files ] pair for HOOK: each file and its place, e.g.
// FASTAS/<genome>.fa. needs maps a need to the run's files (a channel of a list, or a list).
def needLinks(hook, needs) {
    def wanted = hook.needs ?: []
    if (!wanted) {
        return channel.value([[], []])
    }
    channel.empty()
        .mix(*wanted.collect { need ->
            def files = needs[need] instanceof List ? channel.value(needs[need]) : needs[need]
            files.flatMap { list ->
                list.collect { f ->
                    // CALL_GENES writes <genome>_<min_contig_len>.fa; a Hook gets <genome>.fa
                    def name = need == 'fastas' ? (f.name - "_${params.min_contig_len}.fa") + '.fa' : f.name
                    ["${hookNeeds()[need].folder}/${name}", f]
                }
            }
        })
        // sorted, so the task's inputs, and -resume, don't depend on arrival order
        .toSortedList { a, b -> a[0] <=> b[0] }
        .map { pairs -> [pairs*.get(0), pairs*.get(1)] }
}

def ungroup(ch) {
    ch.flatMap { group, files -> (files instanceof List ? files : [files]).collect { tuple(group, it) } }
}

workflow HOOKS {
    take:
    hook_point  // val: a Hook Point name
    hooks       // list: its Hooks (at after_search, with databases given as search labels)
    ch_files    // channel: [ val(group), path(file) ]: the Hook Point's files
    needs       // map: each of hookNeeds() to the run's files, a channel of a list ([:] where Hooks can't have needs)

    main:
    def ch = ch_files
    def hook_input, passed_by
    if (hooks.size() > 0) { (hook_input, passed_by) = hookInputs(ch, hooks[0], hook_point); ch = passed_by.mix(ungroup(SLOT_1(hook_point, hooks[0], hook_input, needLinks(hooks[0], needs)))) }
    if (hooks.size() > 1) { (hook_input, passed_by) = hookInputs(ch, hooks[1], hook_point); ch = passed_by.mix(ungroup(SLOT_2(hook_point, hooks[1], hook_input, needLinks(hooks[1], needs)))) }
    if (hooks.size() > 2) { (hook_input, passed_by) = hookInputs(ch, hooks[2], hook_point); ch = passed_by.mix(ungroup(SLOT_3(hook_point, hooks[2], hook_input, needLinks(hooks[2], needs)))) }
    if (hooks.size() > 3) { (hook_input, passed_by) = hookInputs(ch, hooks[3], hook_point); ch = passed_by.mix(ungroup(SLOT_4(hook_point, hooks[3], hook_input, needLinks(hooks[3], needs)))) }
    if (hooks.size() > 4) { (hook_input, passed_by) = hookInputs(ch, hooks[4], hook_point); ch = passed_by.mix(ungroup(SLOT_5(hook_point, hooks[4], hook_input, needLinks(hooks[4], needs)))) }

    emit:
    files = ch  // [ val(group), path(file) ]
}
