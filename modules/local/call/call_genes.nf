// DRAM's gene-calling image; a custom Gene Caller runs in it too unless it names its own.
def callGenesImage() {
    workflow.containerEngine in ['singularity', 'apptainer'] ?
        'oras://community.wave.seqera.io/library/bbmap_prodigal_pyrodigal_pyrodigal-gv:0f98b311869017fd' :
        'community.wave.seqera.io/library/bbmap_prodigal_pyrodigal_pyrodigal-gv:3a397b03baa0f6fb'
}

process CALL_GENES {
    label 'process_call_genes'
    label 'process_array'

    tag { sample_names.join(',') }

    conda "${moduleDir}/call_genes_environment.yml"
    container "${callGenesImage()}"

    input:
    tuple val(resource_class), val(sample_names),
        path(fastas, stageAs: 'inputs/input??.fa', arity: '1..*')

    output:
    tuple val(sample_names), path("*_called_genes.fna"), emit: prodigal_fna, optional: true
    tuple val(sample_names), path("*_called_genes.faa"), emit: prodigal_faa, optional: true
    tuple val(sample_names), path("*_called_genes_table.tsv"), emit: prodigal_locs_tsv, optional: true
    tuple val(sample_names), path("*_${params.min_contig_len}.fa"), emit: prodigal_filtered_fasta, optional: true
    tuple val(sample_names), path("*_called_genes.gff"), emit: prodigal_gff, optional: true


    script:
    // All three write Prodigal's formats; prodigal has no threads option.
    // With --gene_caller custom, this task only filters the contigs, for CUSTOM_GENE_CALLER.
    def gene_caller = [
        prodigal: 'prodigal',
        pyrodigal: "pyrodigal -j ${task.cpus}",
        pyrodigal_gv: "pyrodigal-gv -j ${task.cpus}",
    ][params.gene_caller]

    sample_names.withIndex().collect { input_fasta, index ->
        def fasta = fastas[index]
        def call_genes = !gene_caller ? '' : """
        ${gene_caller} \\
        -i "${input_fasta}_${params.min_contig_len}.fa" \\
        -o "${input_fasta}_called_genes.gff" \\
        -p ${params.prodigal_mode} \\
        -g ${params.prodigal_trans_table} \\
        -f gff \\
        -d "${input_fasta}_called_genes.fna" \\
        -a "${input_fasta}_called_genes.faa" \\
        ${task.ext.args ?: ''}

        if [ ! -s "${input_fasta}_called_genes.gff" ]; then
            echo "Sample ${input_fasta} - Warning: called genes GFF file is empty or does not exist."
            # Consider managing absent output files for downstream processes here
        else
            # We parse the GFF to create a summary TSV for later use
            parse_faa.sh "${input_fasta}_called_genes.faa" "${input_fasta}_called_genes_table.tsv"

            # Next we need to convert all metadata ID fields from generated unique
            # IDS (1_1, 1_2, 2_1, etc.) to SeqID_GeneNumber (Bin7_1, Bin7_2, etc.)
            gff_replace_id_with_scaffold_gene_number.sh "${input_fasta}_called_genes.gff" "${input_fasta}_called_genes_renamed.gff"
            mv "${input_fasta}_called_genes_renamed.gff" "${input_fasta}_called_genes.gff"
        fi
        """
        """

    reformat.sh \\
    in=${fasta} \\
    out="${input_fasta}_${params.min_contig_len}.fa" \\
    minlength=${params.min_contig_len}

    if [ ! -s "${input_fasta}_${params.min_contig_len}.fa" ]; then
        echo "Sample ${input_fasta} - Error: no contigs after filtering for minimum contig length (${params.min_contig_len})"
        exit 1
    fi
${call_genes}
        """
    }.join('\n')
}

// A custom Gene Caller (params.custom_gene_caller): `script IN OUT [files...] [args]` on one batch of
// genomes. IN holds each genome's contigs, filtered by --min_contig_len, as <genome>.fa; the script
// writes OUT/<genome>.faa, .fna and .gff in Prodigal's formats, which CHECK_HOOK then checks.
process CUSTOM_GENE_CALLER {
    tag { sample_names.join(',') }
    label 'process_call_genes'

    conda { caller.conda ?: "${moduleDir}/call_genes_environment.yml" }
    container { caller.container ?: callGenesImage() }

    input:
    tuple val(sample_names), path(fastas, stageAs: 'staged/*', arity: '1..*')
    val(caller)
    path(script, stageAs: 'caller_script/*')
    path(files, stageAs: 'caller_files/*')

    output:
    // CHECK_HOOK's input: the group, no single in_name, IN, OUT
    tuple val(sample_names), val(''), path('IN/*'), path('OUT'), emit: out

    script:
    def extra = files instanceof List ? files.join(' ') : files
    def link_in = sample_names.collect { "ln -s ../staged/${it}_${params.min_contig_len}.fa IN/${it}.fa" }.join('\n')
    """
    if [ "\$(head -c 2 ${script})" != '#!' ]; then
        echo "Gene Caller ${caller.name}: ${script.name} must start with a #! line (e.g. #!/usr/bin/env python3), so DRAM can run it." >&2
        exit 1
    fi
    cp ${script} run_caller && chmod +x run_caller
    mkdir IN OUT
    ${link_in}
    DRAM_CPUS=${task.cpus} ./run_caller IN OUT ${extra} ${caller.args ?: ''}
    """
}
