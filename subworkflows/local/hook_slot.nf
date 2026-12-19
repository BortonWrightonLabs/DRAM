include { HOOK; CHECK_HOOK } from '../../modules/local/hooks/hook.nf'

// One Hook and its check: a Hook's output reaches the next step only once checked.
workflow HOOK_SLOT {
    take:
    hook_point  // val
    hook        // val: the Hook's map from params.hooks
    ch_files    // channel: [ val(group), val(in_name), path(files) ], one task each
    needed      // [ val(links), path(files) ]: the Hook's needs (HOOKS: needLinks)

    main:
    HOOK(hook_point, hook, file(hook.script), (hook.files ?: []).collect { file(it) }, ch_files, needed)
    CHECK_HOOK(hook_point, ch_files.join(HOOK.out.out).map { [hook.name] + it })

    emit:
    files = CHECK_HOOK.out.files  // [ val(group), path(files) ]
}
