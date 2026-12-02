process MMSEQS_SEARCH {
    label 'process_mmseqs_search'
    label 'process_array'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] ?
        'oras://community.wave.seqera.io/library/python_pandas_hmmer_mmseqs2_pruned:c0498052314d37a1' :
        'community.wave.seqera.io/library/python_pandas_hmmer_mmseqs2_pruned:5fe0d246aae33875' }"

    tag { sample_names.join(',') }

    input:
    tuple( val(resource_class),
        val(sample_names),
        path(query_fasta, stageAs: 'query/*', arity: '1..*'),
        path(gene_locations, stageAs: 'locations/genes??.tsv', arity: '1..*'),
        val(target)  // searchTarget(): sizes CPUs, memory and time in conf/base.config
        )
    path( mmseqs_database )
    val( bit_score_threshold)
    val( rbh_bit_score_threshold )
    path( db_descriptions, stageAs: "db_descriptions.tsv" )
    val( db_name )  // the database file: ${db_name}.mmsdb (Pfam: .mmspro)
    val( db_label )  // names the output files and columns (${db_label}_id, ...)
    val( sensitivity_rounds )  // search in rounds with task.ext.sensitivity_rounds_args (non-Pfam only)


    output:
    tuple val(sample_names), path("mmseqs_out/*___mmseqs_${db_label}.tsv"), emit: mmseqs_search_raw_out, optional: true
    tuple val(sample_names), path("mmseqs_out/*___mmseqs_${db_label}_formatted.csv"), emit: mmseqs_search_formatted_out, optional: true
    //tuple val( input_fasta ), path("mmseqs_out/${input_fasta}___mmseqs_rbh_${db_name}.tsv "), emit: mmseqs_search_rbh_formatted_out, optional: true

    script:
    if (query_fasta.size() != sample_names.size()) {
        error('MMseqs search batches need exactly one protein FASTA per sample')
    }
    def rounds_args = sensitivity_rounds ? task.ext.sensitivity_rounds_args : ''
    if (sensitivity_rounds && !rounds_args) {
        error("--mmseqs_sensitivity_rounds_dbs lists ${db_name}, but ext.sensitivity_rounds_args is empty for its search (see conf/modules.config)")
    }
    def target_db = db_name == 'pfam' ? "${db_name}.mmspro" : "${db_name}.mmsdb"
    def memory_bytes = task.memory ? task.memory.toBytes() : 0L
    // Without an index, MMseqs2 builds one in memory; this lets it split the target to fit.
    def split_args = memory_bytes ? "--split-memory-limit ${(long) (memory_bytes * 0.8 / (1024 * 1024))}M" : ''
    def descriptions = sample_names.withIndex().collect { input_fasta, index ->
        """
    if [ ! -s "mmseqs_out/${input_fasta}___mmseqs_${db_label}.tsv" ]; then
        echo "The file mmseqs_out/${input_fasta}___mmseqs_${db_label}.tsv is empty. Skipping further processing."
    else
        mmseqs_add_descriptions.py "${input_fasta}" "${db_label}" "db_descriptions.tsv" "${bit_score_threshold}" "${gene_locations[index]}" "mmseqs_out/${input_fasta}___mmseqs_${db_label}.tsv" "mmseqs_out/${input_fasta}___mmseqs_${db_label}_formatted.csv"
    fi
        """
    }.join('\n')
    """
    set -euo pipefail
    ln -s ${mmseqs_database}/* ./
    mkdir -p mmseqs_out/tmp

    # MMseqs2 sizes itself from the machine's RAM, not this job's limit. With an
    # index bigger than the job it thrashes until the time limit instead of
    # failing, and --split-memory-limit can't prevent that: the index's stored
    # split wins. So when the index doesn't fit, unlink it here (the work
    # directory holds only symlinks) and let MMseqs2 build its k-mer table in
    # pieces that fit: slower, but in a fraction of the memory.
    split_args="${split_args}"
    # createindex writes <db>.idx, as one file or several (.idx.0, .idx.1, ...): count them all.
    if compgen -G "${target_db}.idx*" > /dev/null; then
        index_bytes=\$(stat -Lc '%s' ${target_db}.idx* | awk '{ total += \$1 } END { print total }')
        # A split index (--format_mmseqs_split) is searched a piece at a time: it needs what it was built for.
        if [ -s "${target_db}.dram_split_memory" ]; then
            index_bytes=\$(cat "${target_db}.dram_split_memory")
        fi
        if [ ${memory_bytes} -gt 0 ] && [ ${memory_bytes} -lt "\${index_bytes}" ]; then
            echo "WARNING: ${target_db}.idx needs \$((index_bytes / 1073741824)) GiB, but this task has ${task.memory}. Searching without the index (slower). Raise --max_memory above that, or build a split index with --format_mmseqs_split." >&2
            rm -f -- ${target_db}.idx ${target_db}.idx.*
        else
            split_args=""
        fi
    fi

    # One query database for the whole batch. E-values depend only on the
    # target, so hits match per-sample searches; qsetid maps them back.
    mmseqs createdb ${query_fasta.join(' ')} query.mmsdb
    printf '%s\\n' ${sample_names.join(' ')} > batch_samples.txt

    if [ "${db_name}" != "pfam" ]; then
        mmseqs search query.mmsdb ${db_name}.mmsdb mmseqs_out/hits.mmsdb mmseqs_out/tmp --threads ${task.cpus} \${split_args} ${rounds_args} ${task.ext.args ?: ''}

        # Filter to only hits with minimum bit score
        mmseqs filterdb --filter-column 2 --comparison-operator ge --comparison-value ${bit_score_threshold} --threads ${task.cpus} mmseqs_out/hits.mmsdb mmseqs_out/passing.mmsdb
        mmseqs rmdb mmseqs_out/hits.mmsdb

        # Filter to only best hit
        mmseqs filterdb mmseqs_out/passing.mmsdb mmseqs_out/best.mmsdb --extract-lines 1
        mmseqs rmdb mmseqs_out/passing.mmsdb

        mmseqs convertalis query.mmsdb ${db_name}.mmsdb mmseqs_out/best.mmsdb mmseqs_out/batch_hits.tsv --threads ${task.cpus} --format-mode 4 --format-output "qsetid,query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,theader"
        mmseqs rmdb mmseqs_out/best.mmsdb
    else
        # Profile search
        mmseqs search query.mmsdb ${db_name}.mmspro mmseqs_out/hits.mmsdb mmseqs_out/tmp -k 5 -s 7 --threads ${task.cpus} \${split_args}
        mmseqs convertalis query.mmsdb ${db_name}.mmspro mmseqs_out/hits.mmsdb mmseqs_out/batch_hits.tsv --threads ${task.cpus} --format-mode 4 --format-output "qsetid,query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,theader"
        mmseqs rmdb mmseqs_out/hits.mmsdb
    fi

    split_mmseqs_batch.sh mmseqs_out/batch_hits.tsv batch_samples.txt "mmseqs_out" "___mmseqs_${db_label}.tsv"
    rm mmseqs_out/batch_hits.tsv
    ${descriptions}
    """
}

/*  Code for kegg RBH - this mayt or may not work, it takes FOREVER to do the reverse search... will test later on riviera
        if [ "${db_name}" == "kegg" ]; then
            # Perform Reverse Best Hit search
            mmseqs search ${db_name}.mmsdb query_database/${input_fasta}.mmsdb  mmseqs_out/${input_fasta}_rbh_${db_name}.mmsdb mmseqs_out/tmp --threads ${task.cpus}

            # Filter Reverse Best Hit to only best hit
            mmseqs filterdb mmseqs_out/${input_fasta}_rbh_${db_name}.mmsdb mmseqs_out/${input_fasta}_${db_name}_rbh_tophit.mmsdb --extract-lines 1

            # Filter Reverse Best Hit  to only hits with minimum bit score
            mmseqs filterdb --filter-column 2 --comparison-operator ge --comparison-value ${rbh_bit_score_threshold} --threads ${task.cpus} mmseqs_out/${input_fasta}_${db_name}_rbh_tophit.mmsdb mmseqs_out/${input_fasta}_${db_name}_tophit_rbh_minbitscore${bit_score_threshold}.mmsdb

            # Convert Reverse Best Hit  results to BLAST outformat 6
            mmseqs convertalis ${db_name}.mmsdb query_database/${input_fasta}.mmsdb mmseqs_out/${input_fasta}_${db_name}_tophit_rbh_minbitscore${bit_score_threshold}.mmsdb mmseqs_out/${input_fasta}___mmseqs_rbh_${db_name}.tsv --threads ${task.cpus}

            # Need additional processing for KEGG RBH
            rbh_mmseqs_filter.py filterdb "mmseqs_out/${input_fasta}___mmseqs_${db_name}.tsv" --reverse "mmseqs_out/${input_fasta}___mmseqs_rbh_${db_name}.tsv" --output "mmseqs_out/${input_fasta}___mmseqs_rbh_${db_name}_combined.tsv"
            mv mmseqs_out/${input_fasta}___mmseqs_rbh_${db_name}_combined.tsv mmseqs_out/${input_fasta}___mmseqs_${db_name}.tsv
        fi

*/
