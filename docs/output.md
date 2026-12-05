# DRAM Output

This is a work in progress, but here is an updated list of output files for DRAM2:

<details open>
  
<summary><strong>ANNOTATE/</strong></summary>

- `raw-annotations.tsv` — Initial gene annotations; with `--mapping`, one `sample:<name>` column per sample at the end (empty for genes the mapping leaves out)  
  Each search's columns start with its database, e.g. `kofam_id`. CAMPER and CANT-HYD are searched twice, with MMseqs2 and with HMMs, and each search has its own columns: `camper_mmseqs_*` and `camper_hmm_*`, `cant_hyd_mmseqs_*` and `cant_hyd_hmm_*`.  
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
- `TRAITS/` — from `--traits`; the same files as `VISUALIZE/TRAITS/`

</details>

<details>
<summary><strong>VISUALIZE/</strong></summary>

From `--visualize`, one folder per sheet: `default`, each `--ecos` sheet, and each `--viz_custom` file. Each holds:

- `heatmap_genome_presence_coverage.html` — interactive heatmap of each rule's Presence or Coverage per genome
- `df_genome.tsv`, `df_vertical_genome.tsv` — the heatmap's values, wide and long
- `df_sample.tsv`, `df_vertical_sample.tsv` — per-sample values, with `--mapping` or Sample Columns

`TRAITS/` — from `--traits`, the same files for the built-in traits sheet; with `--traits_custom`, one folder per sheet inside it (`default` and each custom file). A copy is in `SUMMARIZE/TRAITS/`.

</details>
