//
// Subworkflow with functionality specific to the BortonWrightonLabs/dram pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { CALL_GENES as CALL_GENES_SMALL                } from "../../modules/local/call/call_genes.nf"
include { CALL_GENES as CALL_GENES_MEDIUM               } from "../../modules/local/call/call_genes.nf"
include { CALL_GENES as CALL_GENES_LARGE                } from "../../modules/local/call/call_genes.nf"
include { QUAST                                         } from "../../modules/local/call/quast.nf"
include { CUSTOM_GENE_CALLER                            } from "../../modules/local/call/call_genes.nf"
include { CHECK_HOOK as CHECK_GENE_CALLER               } from "../../modules/local/hooks/hook.nf"
include { GENE_LOCS as CUSTOM_GENE_LOCS                 } from "../../modules/local/annotate/gene_locs.nf"
include { checkScriptEntry                              } from "./hooks.nf"
include {resourceBytes; resourceClass                   } from './utils_resource_classes.nf'
include {bucketFastaBatches; batchMaxBytes; unpackBatchOutputs } from './utils_batches.nf'

// --gene_caller custom runs params.custom_gene_caller (docs/usage.md, Your own Gene Caller).
// Its errors call it "Gene Caller custom".
def customGeneCaller() {
    params.custom_gene_caller instanceof Map ? [name: 'custom'] + params.custom_gene_caller : params.custom_gene_caller
}

// Called with the other option checks before the run starts.
def checkCustomGeneCaller() {
    if (params.gene_caller != 'custom') {
        if (params.custom_gene_caller) {
            error("params.custom_gene_caller is set, but --gene_caller is ${params.gene_caller}; add --gene_caller custom to run it.")
        }
        return
    }
    if (!(params.custom_gene_caller instanceof Map)) {
        error("--gene_caller custom needs params.custom_gene_caller, a map such as [script: '/path/to/caller.py'], set in a config file (see the usage docs, Your own Gene Caller).")
    }
    checkScriptEntry(customGeneCaller(), 'Gene Caller', 'params.custom_gene_caller', ['name', 'script', 'files', 'args', 'container', 'conda'])
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO CALL PRODIGAL
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow CALL {
    take:
    ch_fasta  // channel: [ val(input_fasta name), path(fasta), val(logical bytes) ]

    main:

    // Route each input to a process instance whose initial resources are
    // uniform, allowing supported executors to safely construct job arrays.
    ch_fasta_by_resource = bucketFastaBatches(ch_fasta,
        params.call_batch_size as int,
        batchMaxBytes(params.call_batch_max_size ?: params.resource_class_small_max_size))

    CALL_GENES_SMALL(ch_fasta_by_resource.small)
    CALL_GENES_MEDIUM(ch_fasta_by_resource.medium)
    CALL_GENES_LARGE(ch_fasta_by_resource.large)

    ch_called_genes = CALL_GENES_SMALL.out.prodigal_fna
        .mix(CALL_GENES_MEDIUM.out.prodigal_fna, CALL_GENES_LARGE.out.prodigal_fna)
        .flatMap { names, files -> unpackBatchOutputs(names, files, '_called_genes.fna') }
    // Measure the derived search/assembly artifacts once and carry the result.
    ch_called_proteins = CALL_GENES_SMALL.out.prodigal_faa
        .mix(CALL_GENES_MEDIUM.out.prodigal_faa, CALL_GENES_LARGE.out.prodigal_faa)
        .flatMap { names, files -> unpackBatchOutputs(names, files, '_called_genes.faa') }
        .map { name, file -> tuple(name, file, resourceBytes(file)) }
    ch_gene_locs = CALL_GENES_SMALL.out.prodigal_locs_tsv
        .mix(CALL_GENES_MEDIUM.out.prodigal_locs_tsv, CALL_GENES_LARGE.out.prodigal_locs_tsv)
        .flatMap { names, files -> unpackBatchOutputs(names, files, '_called_genes_table.tsv') }
    ch_gene_gff = CALL_GENES_SMALL.out.prodigal_gff
        .mix(CALL_GENES_MEDIUM.out.prodigal_gff, CALL_GENES_LARGE.out.prodigal_gff)
        .flatMap { names, files -> unpackBatchOutputs(names, files, '_called_genes.gff') }
    ch_filtered_batches = CALL_GENES_SMALL.out.prodigal_filtered_fasta
        .mix(CALL_GENES_MEDIUM.out.prodigal_filtered_fasta, CALL_GENES_LARGE.out.prodigal_filtered_fasta)
    ch_filtered_fasta = ch_filtered_batches
        .flatMap { names, files -> unpackBatchOutputs(names, files, "_${params.min_contig_len}.fa") }
        .map { name, file -> tuple(name, file, resourceBytes(file)) }

    // CALL_GENES only filtered the contigs; the user's caller runs on the same batches, checked
    // like an after_call Hook's output.
    ch_extra_annotations = channel.empty()
    if (params.gene_caller == 'custom') {
        def caller = customGeneCaller()
        CUSTOM_GENE_CALLER(ch_filtered_batches, caller, file(caller.script), (caller.files ?: []).collect { file(it) })
        CHECK_GENE_CALLER('gene_caller', caller.name, CUSTOM_GENE_CALLER.out.out)
        def checked = CHECK_GENE_CALLER.out.files
        ch_called_genes = checked.flatMap { names, files -> unpackBatchOutputs(names, files, '_called_genes.fna') }
        ch_called_proteins = checked.flatMap { names, files -> unpackBatchOutputs(names, files, '_called_genes.faa') }
            .map { name, file -> tuple(name, file, resourceBytes(file)) }
        ch_gene_gff = checked.flatMap { names, files -> unpackBatchOutputs(names, files, '_called_genes.gff') }
        CUSTOM_GENE_LOCS(ch_called_proteins.map { name, faa, _bytes -> tuple(name, faa) })
        ch_gene_locs = CUSTOM_GENE_LOCS.out.prodigal_locs_tsv
        ch_extra_annotations = checked.flatMap { _names, files ->
            (files instanceof List ? files : [files]).findAll { it.name == 'extra_annotations.tsv' }
        }
    }

    // Collect all individual fasta to pass to quast
    ch_called_proteins
        .map { tuple -> tuple[1] }  // Extract only the file path from each tuple
        .collect()                  // Collect all paths into a list
        .set { ch_collected_faa }   // Set the resulting list to ch_collected_faa

    // Collect all individual fasta to pass to quast
    channel.empty()
        .mix( ch_called_genes  )
        .collect()
        .set { ch_collected_fna }

    // Collect all individual fasta to pass to quast
    ch_quast_input_records = channel.empty()
        .mix(
            ch_filtered_fasta.map { _name, file, bytes -> tuple(file, bytes) },
            ch_gene_gff.map { _name, file -> tuple(file, 0L) }
        )
        .collect(flat: false)
    ch_collected_fasta = ch_quast_input_records.map { records -> records.collect { it[0] } }

    // Run QUAST on individual FASTA file combined with respective GFF
    ch_quast_input = ch_quast_input_records
        .map { records ->
            tuple(resourceClass(records.collect { it[1] as long }.sum(0L) as long),
                records.collect { it[0] })
        }
    QUAST(ch_quast_input)
    ch_quast_stats = QUAST.out.quast_collected_out

    emit:
    ch_quast_stats
    ch_gene_locs  // channel: [ val(input_fasta name), path(gene_locs_tsv) ]
    ch_called_genes // channel: [ val(input_fasta name), path(called_genes_file.fna) ]
    ch_called_proteins  // channel: [ val(input_fasta name), path(called_proteins_file.faa), val(logical bytes) ]
    ch_collected_faa
    ch_collected_fna
    ch_collected_fasta
    ch_gene_gff          // channel: [ val(input_fasta name), path(gff) ]
    ch_filtered_fasta    // channel: [ val(input_fasta name), path(fasta), val(bytes) ]
    ch_extra_annotations // channel: path(extra_annotations.tsv), one per call batch whose custom Gene Caller wrote one
}
