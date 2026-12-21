include { HMM_SEARCH_WORKFLOW } from '../../subworkflows/local/hmm_search_workflow.nf'
include { HMM_SEARCH_WORKFLOW as HMM_EMPTY } from '../../subworkflows/local/hmm_search_workflow.nf'
include { MMSEQS_SEARCH_WORKFLOW } from '../../subworkflows/local/mmseqs_search_workflow.nf'
include { resourceBytes } from '../../subworkflows/local/utils_resource_classes.nf'

workflow DATABASE_TESTS {
    def fixture = file(params.fixtures)
    def names = ['alpha', 'beta', 'nohit', 'medium', 'large']
    def hmm_queries = channel.fromList(names.reverse()).map { name ->
        def query = fixture.resolve("${name}.faa")
        tuple(name, query, fixture.resolve("${name}.tsv"), resourceBytes(query))
    }
    def mmseqs_queries = hmm_queries
    def info = fixture.resolve('info.tsv')
    def hmm = fixture.resolve('target.hmm')
    def target = fixture.resolve('target')
    // Rows as db_search.nf builds them: hmm [label, db, info, e_value, ec_from_info, strict, extra_columns],
    // mmseqs [label, name, db, descriptions, rounds]. Two MMseqs2 databases share one call.
    HMM_SEARCH_WORKFLOW(hmm_queries, channel.of(['kofam', hmm, info, 1e-15, true, false, false]))
    HMM_EMPTY(channel.empty(), channel.of(['empty', hmm, info, 1e-15, false, false, false]))
    MMSEQS_SEARCH_WORKFLOW(mmseqs_queries, channel.fromList([
        ['kegg', 'kegg', target, info, false],
        ['camper_mmseqs', 'camper', target, info, false],
    ]), 60, 350)

    HMM_SEARCH_WORKFLOW.out.formatted_hits.map { name, label, result ->
        assert label == 'kofam'
        assert result.text.trim() == "${name}:kofam"
        name
    }.toSortedList().subscribe { assert it == ['alpha', 'beta', 'large', 'medium'] }
    // Each database's hits come back under its own label.
    def formatted = MMSEQS_SEARCH_WORKFLOW.out.mmseqs_search_formatted_out
    ['kegg', 'camper_mmseqs'].each { label ->
        formatted.filter { _name, hit_label, _result -> hit_label == label }
            .map { name, _label, result ->
                assert result.text.trim() == "${name}:${label}"
                name
            }.toSortedList().subscribe { assert it == ['alpha', 'beta', 'large', 'medium'] }
    }
    MMSEQS_SEARCH_WORKFLOW.out.mmseqs_search_raw_out.toList().subscribe { assert it.size() == 10 }
    HMM_EMPTY.out.formatted_hits.toList().subscribe { assert it.empty }
}

workflow {
    DATABASE_TESTS()
}
