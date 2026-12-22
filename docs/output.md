# DRAM Output

This is a work in progress, but here is an updated list of output files for DRAM2:

<details open>
  
<summary><strong>ANNOTATE/</strong></summary>

- `raw-annotations.tsv` — Initial gene annotations; with `--mapping`, one `sample:<name>` column per sample at the end (empty for genes the mapping leaves out)  
  Each search's columns start with its database, e.g. `kofam_id`. CAMPER and CANT-HYD are searched twice, with MMseqs2 and with HMMs, and each search has its own columns: `camper_mmseqs_*` and `camper_hmm_*`, `cant_hyd_mmseqs_*` and `cant_hyd_hmm_*`.  
  With `--input_fasta`, `scaffold_length` is each gene's contig length in bases.  
  `contig` is the genome and `scaffold` joined with `_`, unique across genomes as `scaffold` is not: `--fasta_column contig` gives per-contig tables. Two contigs that would join to the same name, such as (`A_B`, `C`) and (`A`, `B_C`), stop the run. The check covers one run: annotations from other runs, merged or added to, keep the `contig` they had, which is empty for runs made before DRAM wrote it.  
- `raw_rrna_scan.tsv` — rRNA scan results  
- `collected_rrnas.tsv` — Filtered rRNAs  
- `collected_trnas.tsv` — Filtered tRNAs  

**Subdirectories:**
- `HMM_SEARCH/` — HMM-based functional annotation results  
- `MMSEQ2/` — Sequence similarity search results  
- `PRODIGAL/` — Gene predictions  
- `QUAST/` — Assembly quality metrics  
- `RENAMED_GFFS/` — Standardized GFF files  
- `RENAMED_HEADERS/` — Renamed FASTA headers  

</details>

<details>
<summary><strong>HOOKS/</strong></summary>

- `<Hook Point>/<Hook name>/` — the files a Hook wrote under `OUT/extras/`, only if it wrote any (see [Hooks](usage.md#hooks))

</details>

<details>
<summary><strong>multiqc/</strong></summary>

- `multiqc_report.html` — Aggregated QC report (HTML)
- `multiqc_data/` — subdirectory containing tool information and multiqc log

</details>

<details>
  
<summary><strong>pipeline_info/</strong></summary>
  - contains logs, pipeline parameters, and execution traces

</details>

<details>
<summary><strong>SUMMARIZE/</strong></summary>

From `--summarize`; each table is written as a `.tsv` (every sheet in one table, named in a `sheet` column) and an `.xlsx` (one worksheet per sheet).

- `topic_summary.{tsv,xlsx}` — per-genome gene counts for the topic Summarize Sheets (`--topics`)
- `ecosystem_summary.{tsv,xlsx}` — per-genome gene counts for the Gene IDs the ecosystem sheets use (`--ecos`)
- `custom_summary.{tsv,xlsx}` — with `--sum_custom`
- `custom_derived_summary.{tsv,xlsx}` — with `--viz_custom`, counted like the ecosystem sheets
- `<sheet>/` — from `--visualize`, one folder per Visualize sheet (`default`, each `--ecos` sheet, each `--viz_custom` file), holding the tables behind its heatmap:
  - `df_genome.tsv`, `df_vertical_genome.tsv` — each rule's Presence or Coverage per genome, wide and long
  - `df_sample.tsv`, `df_vertical_sample.tsv` — per-sample values, with `--mapping` or Sample Columns
  - `df_genome_abundance.tsv`, `df_sample_abundance.tsv` — with `--mapping`, each rule's Mean Sample Abundance per genome and Sample Abundance per sample, wide like `df_genome.tsv`. A rule's abundance sums only the hits that made it true, so one true only through `not(...)` or a row filter has abundance 0
  - `df_genome_genes.tsv`, `df_sample_genes.tsv` — for a sheet with a rule calling `cluster()`, or a rule function of yours that returns genes: the genes that made each rule true, one row per rule and gene, with their contig, position and Gene IDs
- `TRAITS/` — from `--traits`, the same tables for the built-in traits sheet; with `--traits_custom`, one folder per sheet inside it (`default` and each custom file)

A rule sheet with a `tier` column keeps it in these tables and in its summary; see Rule Tiers in the [dram-rules README](https://github.com/BortonWrightonLabs/dram-rules#rules-file).

</details>

<details>
<summary><strong>VISUALIZE/</strong></summary>

The heatmaps, in the same folders as their tables under `SUMMARIZE/`:

- `<sheet>/heatmap_genome_presence_coverage.html` — from `--visualize`; interactive heatmap of each rule's Presence or Coverage per genome
- `TRAITS/` — from `--traits`, the same for the traits sheets

</details>
