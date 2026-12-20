include { RENAME as RENAME_PROTEINS } from "../../modules/local/rename/rename.nf"
include { RENAME as RENAME_FNA      } from "../../modules/local/rename/rename.nf"
include { CALL                   } from "../../subworkflows/local/call.nf"
include { DB_SEARCH              } from "../../subworkflows/local/db_search.nf"
include { GENE_LOCS              } from "../../modules/local/annotate/gene_locs.nf"
include { GENE_LOCS as HOOKED_GENE_LOCS } from "../../modules/local/annotate/gene_locs.nf"
include { HOOKS as AFTER_CALL; hooksAt } from "./hooks.nf"
include { MERGE_EXTRA_ANNOTATIONS } from "../../modules/local/hooks/hook.nf"
include { GENERATE_GFF  } from "../../modules/local/add_and_combine/generate_gff.nf"
include { resourceBytes } from './utils_resource_classes.nf'
include { batchManifestToTuples; collectNamePathTuples } from './utils_channels.nf'
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO ANNOTATE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow ANNOTATE {
    take:
    ch_fasta  // channel: [ val(input_fasta name), path(fasta), val(logical bytes) ]
    default_sheet // Path to dummy sheet
    call     // boolean: whether gene calling flag is set
    use_kegg
    use_kofam
    use_dbcan
    use_camper
    use_fegenie
    use_methyl
    use_canthyd
    use_sulfur
    use_pfam
    use_merops
    use_uniref
    use_metals
    use_antismash
    use_rgi
    use_card
    use_tcdb
    use_dram_db
    use_vog
    mapping  // list: the mapping file, or [] for none

    main:
    // n_fastas = 0
    ch_combined_annotations = default_sheet

    ch_quast_stats = default_sheet
    ch_gene_gff = channel.empty()
    ch_filtered_fasta = channel.empty()
    ch_called_genes = channel.empty()
    ch_extra_annotations = channel.empty()

    if (call){
        CALL( ch_fasta )
        ch_quast_stats = CALL.out.ch_quast_stats
        ch_gene_locs = CALL.out.ch_gene_locs
        ch_called_proteins = CALL.out.ch_called_proteins
        ch_gene_gff = CALL.out.ch_gene_gff
        ch_filtered_fasta = CALL.out.ch_filtered_fasta
        ch_called_genes = CALL.out.ch_called_genes
        ch_extra_annotations = CALL.out.ch_extra_annotations

    }
    else {
        ch_called_proteins = channel
            .fromPath(file(params.input_genes) / params.genes_fmt, checkIfExists: true)
            .ifEmpty { exit 1, "If you specify --annotate without --call, you must provide a fasta file of called genes using --input_genes. Cannot find any called gene fasta files matching: ${params.input_genes}\n Path needs to follow pattern: path/to/directory/" }
            .map { file ->
                def input_fastaName = file.getBaseName()
                tuple(input_fastaName, file)
            }

        ch_called_genes = channel
            .fromPath(file(params.input_genes) / params.genes_fna_fmt)
            .map { file ->
                def input_fastaName = file.getBaseName()
                tuple(input_fastaName, file)
            }

        ch_called_genes.ifEmpty{ log.warn("No genes matching `genes_fna_fmt` found. Skipping all processes needing called_genes/fna files") }

        if(params.rename) {

            def ch_called_proteins_collected = collectNamePathTuples(ch_called_proteins)
            RENAME_PROTEINS( ch_called_proteins_collected )
            ch_called_proteins = batchManifestToTuples(RENAME_PROTEINS.out.renamed_batch)

            def ch_called_genes_collected = collectNamePathTuples(ch_called_genes, true)
            RENAME_FNA( ch_called_genes_collected )
            ch_called_genes = batchManifestToTuples(RENAME_FNA.out.renamed_batch)
        }

        // input_genes is the final logical query for all downstream searches.
        ch_called_proteins = ch_called_proteins
            .map { name, proteins -> tuple(name, proteins, resourceBytes(proteins)) }

        GENE_LOCS( ch_called_proteins.map { name, proteins, _bytes -> tuple(name, proteins) })
        ch_gene_locs = GENE_LOCS.out.prodigal_locs_tsv

        // n_fastas = file("$params.input_genes/${params.genes_fmt}").size()

    }

    // after_call Hooks: one task per genome on its .faa, and .fna and .gff where there are any.
    // The gene locations are rebuilt from the Hook's .faa, so searches see only the genes it kept.
    def after_call_hooks = hooksAt('after_call')
    if (after_call_hooks) {
        ch_genome_genes = ch_called_proteins.map { name, proteins, _bytes -> tuple(name, proteins) }
            .join(ch_called_genes, remainder: true)
            .join(ch_gene_gff, remainder: true)
        AFTER_CALL('after_call', after_call_hooks,
            ch_genome_genes.flatMap { name, faa, fna, gff -> [faa, fna, gff].findAll { it }.collect { tuple(name, it) } }, [:])
        // Files keep their names through a Hook, so match each back to its kind by name.
        ch_hooked = AFTER_CALL.out.files.groupTuple()
            .join(ch_genome_genes)
            .map { name, files, faa, fna, gff ->
                def by_name = files.collectEntries { [(it.name): it] }
                tuple(name, by_name[faa.name], fna ? by_name[fna.name] : null, gff ? by_name[gff.name] : null)
            }
        ch_called_proteins = ch_hooked.map { name, faa, _fna, _gff -> tuple(name, faa, resourceBytes(faa)) }
        ch_called_genes = ch_hooked.filter { it[2] }.map { name, _faa, fna, _gff -> tuple(name, fna) }
        ch_gene_gff = ch_hooked.filter { it[3] }.map { name, _faa, _fna, gff -> tuple(name, gff) }
        HOOKED_GENE_LOCS(ch_hooked.map { name, faa, _fna, _gff -> tuple(name, faa) })
        ch_gene_locs = HOOKED_GENE_LOCS.out.prodigal_locs_tsv
    }

    if (params.annotate){
        DB_SEARCH(
            ch_gene_locs,
            ch_called_proteins,
            ch_filtered_fasta,
            ch_gene_gff,
            ch_called_genes,
            default_sheet,
            use_kegg,
            use_kofam,
            use_dbcan,
            use_camper,
            use_fegenie,
            use_methyl,
            use_canthyd,
            use_sulfur,
            use_pfam,
            use_merops,
            use_uniref,
            use_metals,
            use_antismash,
            use_rgi,
            use_card,
            use_tcdb,
            use_dram_db,
            use_vog,
            call,
            mapping
            )
        ch_combined_annotations = DB_SEARCH.out.ch_combined_annotations
        // A custom Gene Caller's extra_annotations.tsv files, merged by gene (none: unchanged)
        if (call && params.gene_caller == 'custom') {
            MERGE_EXTRA_ANNOTATIONS('custom', ch_combined_annotations, ch_extra_annotations.collect().ifEmpty([]))
            ch_combined_annotations = MERGE_EXTRA_ANNOTATIONS.out.annotations
        }
    }

    emit:
    ch_combined_annotations
    ch_filtered_fasta  // [ val(input_fasta name), path(fasta), val(bytes) ]: the contigs genes were called on
    // the genes as after_call Hooks left them, for Hooks' needs
    ch_called_proteins  // [ val(input_fasta name), path(faa), val(bytes) ]
    ch_called_genes     // [ val(input_fasta name), path(fna) ]
    ch_gene_gff         // [ val(input_fasta name), path(gff) ]
    ch_quast_stats

}
