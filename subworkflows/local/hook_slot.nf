include { HOOK; CHECK_HOOK } from '../../modules/local/hooks/hook.nf'

// One Hook and its check: a Hook's output reaches the next step only once checked.
workflow HOOK_SLOT {
    take:
    hook_point  // val
    hook        // val: the Hook's map from params.hooks
    ch_files    // channel: the Hook Point's files

    main:
    HOOK(hook_point, hook, file(hook.script), (hook.files ?: []).collect { file(it) }, ch_files)
    CHECK_HOOK(hook_point, hook.name, ch_files, HOOK.out.out)

    emit:
    files = CHECK_HOOK.out.annotations
}
