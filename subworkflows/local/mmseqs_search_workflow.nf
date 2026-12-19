include { MMSEQS_SEARCH as SEARCH_SMALL; MMSEQS_SEARCH as SEARCH_MEDIUM; MMSEQS_SEARCH as SEARCH_LARGE } from '../../modules/local/annotate/mmseqs_search.nf'
include { MMSEQS_SEARCH_GPU as SEARCH_GPU_SMALL; MMSEQS_SEARCH_GPU as SEARCH_GPU_MEDIUM; MMSEQS_SEARCH_GPU as SEARCH_GPU_LARGE } from '../../modules/local/annotate/mmseqs_search_gpu.nf'
include { bucketSearchBatches; unpackBatchOutputs; batchMaxBytes } from './utils_batches.nf'
include { searchTarget } from './utils_resource_classes.nf'

// Every batch searches every database; each task is one batch against one database.
def searchInputs(queries, databases) {
    def buckets = bucketSearchBatches(queries,
        params.search_batch_size as int,
        batchMaxBytes(params.search_batch_max_size))
    def rows = databases.map { row -> row + [searchTarget(row[2])] }
    return [small: buckets.small.combine(rows), medium: buckets.medium.combine(rows), large: buckets.large.combine(rows)]
}

// Restores per-sample (name, label, file) from batch outputs: (names, label, files).
def unpackMmseqs(ch, String suffix) {
    ch.flatMap { names, label, files -> unpackBatchOutputs(names, files, "___mmseqs_${label}${suffix}").collect { name, file -> tuple(name, label, file) } }
}

workflow MMSEQS_SEARCH_WORKFLOW {
    take:
    queries
    databases  // channel: one mmseqsRow() per database (subworkflows/local/db_search.nf)
    bit_score_threshold
    rbh_bit_score_threshold

    main:
    inputs = searchInputs(queries, databases)
    SEARCH_SMALL(inputs.small, bit_score_threshold, rbh_bit_score_threshold)
    SEARCH_MEDIUM(inputs.medium, bit_score_threshold, rbh_bit_score_threshold)
    SEARCH_LARGE(inputs.large, bit_score_threshold, rbh_bit_score_threshold)

    raw = unpackMmseqs(SEARCH_SMALL.out.mmseqs_search_raw_out
        .mix(SEARCH_MEDIUM.out.mmseqs_search_raw_out, SEARCH_LARGE.out.mmseqs_search_raw_out), '.tsv')
    formatted = unpackMmseqs(SEARCH_SMALL.out.mmseqs_search_formatted_out
        .mix(SEARCH_MEDIUM.out.mmseqs_search_formatted_out, SEARCH_LARGE.out.mmseqs_search_formatted_out), '_formatted.csv')

    emit:
    mmseqs_search_raw_out = raw
    mmseqs_search_formatted_out = formatted
}

workflow MMSEQS_SEARCH_GPU_WORKFLOW {
    take:
    queries
    databases  // channel: one mmseqsRow() per database (subworkflows/local/db_search.nf)
    bit_score_threshold
    rbh_bit_score_threshold

    main:
    inputs = searchInputs(queries, databases)
    SEARCH_GPU_SMALL(inputs.small, bit_score_threshold, rbh_bit_score_threshold)
    SEARCH_GPU_MEDIUM(inputs.medium, bit_score_threshold, rbh_bit_score_threshold)
    SEARCH_GPU_LARGE(inputs.large, bit_score_threshold, rbh_bit_score_threshold)

    raw = unpackMmseqs(SEARCH_GPU_SMALL.out.mmseqs_search_raw_out
        .mix(SEARCH_GPU_MEDIUM.out.mmseqs_search_raw_out, SEARCH_GPU_LARGE.out.mmseqs_search_raw_out), '.tsv')
    formatted = unpackMmseqs(SEARCH_GPU_SMALL.out.mmseqs_search_formatted_out
        .mix(SEARCH_GPU_MEDIUM.out.mmseqs_search_formatted_out, SEARCH_GPU_LARGE.out.mmseqs_search_formatted_out), '_formatted.csv')

    emit:
    mmseqs_search_raw_out = raw
    mmseqs_search_formatted_out = formatted
}
