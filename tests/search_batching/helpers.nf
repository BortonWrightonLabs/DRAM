include { packSearchBatches; unpackBatchOutputs } from '../../subworkflows/local/utils_batches.nf'
include { resourceClass } from '../../subworkflows/local/utils_resource_classes.nf'

workflow {
    def mib = 1024L * 1024L
    def gib = 1024L * 1024L * 1024L
    def record = { name, bytes -> [name, file("/tmp/${name}.faa"), file("/tmp/${name}.tsv"), bytes] }
    assert [200 * mib, 200 * mib + 1, gib, gib + 1].collect { resourceClass(it) } == ['small', 'medium', 'medium', 'large']
    def records = ['c', 'a', 'e', 'b', 'd'].collect { record(it, 4L) }
    def batches = packSearchBatches(records, 2, 8L)
    assert batches.collect { it[1] } == [['a', 'b'], ['c', 'd'], ['e']]
    assert packSearchBatches(records.reverse(), 2, 8L) == batches
    assert packSearchBatches(records, 10, 3L).every { it[1].size() == 1 }
    // Small runs: up to batch_size per batch, at least batch_size batches, split evenly.
    def sizes = { k, size -> packSearchBatches((1..k).collect { record(String.format('s%03d', it), 1L) }, size, 8L).collect { it[1].size() } }
    assert sizes(5, 10) == [1] * 5
    assert sizes(15, 10) == [2] * 7 + [1]
    assert sizes(50, 10) == [5] * 10
    assert sizes(100, 10) == [10] * 10
    assert sizes(105, 10).with { it.size() == 11 && it.sum() == 105 && it.max() - it.min() <= 1 }
    def four = ['b', 'c', 'd', 'e'].collect { record(it, 1L) }
    assert packSearchBatches([record('a', 8L)] + four, 2, 8L)*.getAt(1) == [['a', 'b'], ['c', 'd'], ['e']]
    assert packSearchBatches([record('a', 9L)] + four, 2, 8L)*.getAt(1) == [['b', 'c'], ['d', 'e'], ['a']]
    assert packSearchBatches([], 10, 8L) == []
    // Resource class uses the largest individual query, not the batch total.
    assert packSearchBatches(['a', 'b', 'c', 'd', 'e'].collect { record(it, 150 * mib) }, 2, gib)[0][0] == 'small'
    // Inputs below the threshold can share a batch even when their classes differ.
    def mixed = packSearchBatches([record('a', 1L), record('b', 20 * gib + 1)] + ['c', 'd', 'e'].collect { record(it, 1L) }, 2, 100 * gib)
    assert mixed[0][1] == ['a', 'b']
    assert mixed[0][0] == 'large'
    if (params.duplicate_test) {
        packSearchBatches([record('a', 1L), record('a', 2L)], 2, gib)
    }
    assert unpackBatchOutputs(['a', 'b'], file('/tmp/b___hits.csv'), '___hits.csv') == [tuple('b', file('/tmp/b___hits.csv'))]
    assert unpackBatchOutputs(['a___b', 'a'], [file('/tmp/a___b___hits.csv')], '___hits.csv')*.getAt(0) == ['a___b']
    println 'Search batch helper assertions passed'
}
