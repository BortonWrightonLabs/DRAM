include { HMM_SEARCH as SEARCH_SMALL; HMM_SEARCH as SEARCH_MEDIUM; HMM_SEARCH as SEARCH_LARGE } from '../../modules/local/annotate/hmmsearch.nf'
include { bucketSearchBatches; unpackBatchOutputs; batchMaxBytes } from './utils_batches.nf'
include { searchTarget } from './utils_resource_classes.nf'

workflow HMM_SEARCH_WORKFLOW {
    take:
    queries
    databases  // channel: one hmmRow() per database (subworkflows/local/db_search.nf)

    main:
    buckets = bucketSearchBatches(queries,
        params.search_batch_size as int,
        batchMaxBytes(params.search_batch_max_size))
    // Every batch searches every database; each task is one batch against one database.
    rows = databases.map { row -> row + [searchTarget(row[1])] }

    SEARCH_SMALL(buckets.small.combine(rows))
    SEARCH_MEDIUM(buckets.medium.combine(rows))
    SEARCH_LARGE(buckets.large.combine(rows))

    formatted = SEARCH_SMALL.out.formatted_hits
        .mix(SEARCH_MEDIUM.out.formatted_hits, SEARCH_LARGE.out.formatted_hits)
        .flatMap { names, label, files -> unpackBatchOutputs(names, files, "___formatted_${label}_hits.csv").collect { name, file -> tuple(name, label, file) } }

    emit:
    formatted_hits = formatted
}
