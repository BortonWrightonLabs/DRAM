# Changelog

All notable changes to this project will be documented in this file.

## 2.0.0-beta48 - 2026-12-22

[9cb128a](https://github.com/BortonWrightonLabs/DRAM/commit/9cb128a4941da28fb12be7934443f4fba707c5d3)...[0fa8391](https://github.com/BortonWrightonLabs/DRAM/commit/0fa839199c837b228415e7404fb07b7f30a1d0d6)

### Highlights

DRAM2 can now be extended without a fork: Hooks, your own Gene Callers, searches and databases, and Extensions that package them (see "Extensions" in the usage docs). Pfam is back.

**Download Pfam, FeGenie and DRAM DB again from Globus.** beta48 checks each one's `version.txt` and stops a run on an older copy.

What changes for an existing run:

- **Pfam** is searched again, with HMMER and each family's gathering cut-offs (`--anno_dbs pfam`). `--pfam_db` is now a folder holding `Pfam-A.hmm`.
- **`--anno_dbs default`** searches `--default_anno_dbs` (`kofam,dbcan,dram_db`), and `--annotate` with no database chosen now searches that set instead of nothing.
- **pyrodigal** is the default Gene Caller: the same genes as Prodigal, about 2.7x faster. `--gene_caller prodigal` keeps Prodigal; `pyrodigal_gv` is there for viruses.
- **Database versions**: FeGenie, DRAM DB and Pfam check `version.txt`, as dbCAN does, and stop a run on an old copy, which is why they need downloading again.
- **`raw-annotations.tsv`** gains `contig` (genome and scaffold, unique across genomes; `--fasta_column contig` gives per-contig tables), `scaffold_length`, and descriptions for VOG, FeGenie, DRAM DB, Metals and Sulfur hits. CAMPER MMseqs2 hits are named by accession and kept from B rank up.
- **Summaries**: visualize and traits tables gain a `tier` column; TCDB labels use `-` (`2.A.6.2.2-P31224`); lowercase KOs are capitalised; a dbCAN subfamily counts toward its family and `*_EC` columns count as EC numbers, so some counts go up. Heatmaps are titled by their sheet.

On the OWC test genomes, the same command as beta47 gives identical genes, hits and counts; the differences are the new columns, the renamed labels and one duplicate topic row.

Breaking:

- With `--mapping`, abundances move to `df_genome_abundance.tsv` and `df_sample_abundance.tsv`, and sum only the hits that made a rule true.
- Custom rule sheets group with `(...)`, not `[...]`; `column@id` names an annotation column.
- Per-database process selectors such as `withName: '.*:MMSEQS_KEGG:SEARCH_LARGE'` no longer match; see "Overriding labels and process resources".
- A Hook or custom Gene Caller whose `extra_annotations.tsv` writes its own `contig` column now stops the run.

### Features

- Search your own MMseqs2 and HMM databases (--custom_mmseqs_dbs, --custom_hmm_dbs) ([#582](https://github.com/BortonWrightonLabs/DRAM/pull/582)) ([9746775](https://github.com/BortonWrightonLabs/DRAM/commit/974677569b56bb95a08126a62167465d68eb9271))

  * feat: search your own MMseqs2 and HMM databases (--custom_mmseqs_dbs, --custom_hmm_dbs)

  Each option takes comma-separated paths (an .mmsdb file; an .hmm file or a
  folder of them). Each database is named after its file, which names its
  columns in raw-annotations.tsv; a name shared by two custom databases or
  taken from a built-in one stops the run. An optional
  <name>_descriptions.tsv next to the database adds descriptions, and the
  log says which file each database used. Custom MMseqs2 searches use
  --bit_score_threshold and custom HMM searches --custom_hmm_e_value.

  A config can now set the cut-off per database for any search
  (ext.bit_score_threshold on MMSEQS_SEARCH / MMSEQS_SEARCH_GPU, ext.e_value
  on HMM_SEARCH), and ext.args on HMM_SEARCH now reaches hmm_search.py.

  * chore: remove the unused kegg, uniref, merops and dbcan e-value options

  Nothing read --kegg_e_value, --uniref_e_value, --merops_e_value or
  --dbcan_e_value: MMseqs2 searches filter on --bit_score_threshold, as
  DRAM1 did, and dbCAN runs with run_dbcan's own cut-offs.

  * docs: say MMseqs2 targets missing from a descriptions file get their FASTA header


- Pass ext.args to GPU MMseqs2, barrnap, tRNAscan-SE and QUAST ([0e0657f](https://github.com/BortonWrightonLabs/DRAM/commit/0e0657ff78f415639622dea4d53c151e2cb795d9))

  A config's ext.args now reaches every external tool DRAM runs, not only the
  CPU MMseqs2 search, the HMM search and Refine. barrnap's --kingdom bac and
  tRNAscan-SE's -G, hard-coded before, are now the ext.args defaults in
  conf/modules.config, so archaeal runs can set --kingdom arc and -A.

  barrnap's own error now reaches the task log instead of being captured.
  usage.md has a "Tool options" section with an example.


- Run your own scripts on the annotations before Refine (params.hooks, after_combine) ([7986630](https://github.com/BortonWrightonLabs/DRAM/commit/79866308b36b658f172f62a4d93866c4062671a9))

  A Hook is a user's script that DRAM runs at a Hook Point, set in a config
  file as params.hooks. The first Hook Point is after_combine: the annotations
  just before Refine. DRAM runs `script IN OUT [files...] [args]`, each Hook in
  its own task with its own container or conda environment if it names one,
  and up to 5 Hooks per Hook Point in the order listed.

  A check step, in DRAM's environment, stops the run naming the Hook if its
  output drops query_id or input_fasta, moves or adds genes. New genes and
  columns can come through OUT/extra_annotations.tsv, merged by gene.
  usage.md has a Hooks section; tests/hooks holds working examples.


- --gene_caller picks prodigal, pyrodigal or pyrodigal_gv ([535f6c2](https://github.com/BortonWrightonLabs/DRAM/commit/535f6c222315e3be64306029e596463ea66fe990))

  pyrodigal reimplements Prodigal and is faster; pyrodigal-gv adds models
  for giant viruses and phages with alternative genetic codes. All three
  write Prodigal's .faa/.fna/.gff, and --prodigal_mode and
  --prodigal_trans_table apply to each. On a 10 Mb Bradyrhizobium genome
  both called the same genes as Prodigal, in meta and single mode,
  pyrodigal 2.5 times faster.

  CALL_GENES gets its own container (bbmap, prodigal, pyrodigal,
  pyrodigal-gv) so QUAST's is unchanged, and takes ext.args. The GFF
  renaming took the gene number from the second part of the ID, which
  pyrodigal writes as <scaffold>_<n>; it now takes the last part, which
  is the same for Prodigal's <seq>_<n>.


- After_search Hooks change one database's hits before combine ([28cd576](https://github.com/BortonWrightonLabs/DRAM/commit/28cd57662c9dd77016efdc26b74f108928c167d6))

  A Hook at after_search names its databases, by --anno_dbs name or column
  label (camper is both its searches), and runs once per database on every
  genome's formatted hits. A name the run doesn't search stops the run.
  Its output must return every file, keep query_id, and add no hits for
  genes the search didn't hit.

  HOOK and CHECK_HOOK now take [group, files], so one Hook task can hold
  many files; search outputs carry (name, label, file). Only
  after_combine's checked raw-annotations.tsv is published.


- After_call Hooks change the called genes before searching ([8b889a4](https://github.com/BortonWrightonLabs/DRAM/commit/8b889a4f822eeecd86d7bfbb00f7a2a4f1eb31ee))

  A Hook at after_call runs once per genome on its .faa, and its .fna and
  .gff when DRAM has them (gene calling or --input_genes). It may drop
  genes, but a gene in two of the files must stay in both or leave both,
  and it may add none. The gene location table is rebuilt from the Hook's
  .faa, so searches and combine see only the genes it kept, and the
  checked files replace the published called genes.


- Pyrodigal is the default Gene Caller ([a035d51](https://github.com/BortonWrightonLabs/DRAM/commit/a035d51b4af1407fec6e1e3cbe1136a067c9e073))

  pyrodigal calls the same genes as Prodigal and is faster, so
  --gene_caller now defaults to it; --gene_caller prodigal keeps Prodigal.

  On the first 52 genomes of Dataset 3 (228,933 genes), at 1 CPU each:
  byte-identical .faa, the same coordinates and strands for every gene,
  2,425 s for Prodigal against 891 s (2.7x; 2.3x to 5.5x per genome).

  The GFFs differ: the source column names pyrodigal, and pyrodigal's
  score/sscore (and on some genes conf) attributes differ from Prodigal's.
  Nothing in DRAM reads those. The OWC snapshot's two GFF checksums are
  re-recorded for that; every other output is unchanged.


- Custom Searches run your own search tool next to MMseqs2 and HMM ([b85d7a6](https://github.com/BortonWrightonLabs/DRAM/commit/b85d7a6c9db6e4f9ba52fb99c0284692f1dfbf4d))

  params.custom_searches lists scripts DRAM runs as `script IN OUT
  [files...] [args]` on each batch of genomes' .faa files, in their own
  container if they name one. Each writes OUT/<faa stem>.tsv with query_id,
  <name>_id and only <name>_* columns; CHECK_CUSTOM_SEARCH checks that in
  DRAM's environment and hands combine <genome>___<name>_hits.csv. A name
  may not repeat or take a database's; after_search Hooks can name it.

  Hook and Custom Search entries share one check (checkScriptEntry).


- --gene_caller custom runs your own Gene Caller ([6901ba4](https://github.com/BortonWrightonLabs/DRAM/commit/6901ba48ae300f028385da66333cfdc4e59c95b3))

  params.custom_gene_caller = [script:, files:, args:, container:/conda:]
  runs as `script IN OUT [files...] [args]` on each call batch. IN holds
  the contigs after the --min_contig_len filter, as <genome>.fa; the script
  writes OUT/<genome>.faa, .fna and .gff in Prodigal's formats.

  CALL_GENES then only filters the contigs. check_hook.py's new gene_caller
  check (run by CHECK_HOOK under the alias CHECK_GENE_CALLER) requires the
  three files per genome and nothing else, Prodigal .faa headers, genes
  named <contig>_<number> for a contig in IN, and a .fna record and a GFF
  ID= for each gene. The checked files are published as DRAM's own, gene
  locations are read from the .faa, and after_call Hooks run on them.

  Without its own container the script runs in DRAM's gene-calling image
  (Python 3 and pyrodigal). extra_annotations.tsv from a Gene Caller is
  left for a follow-up and is rejected for now.


- A custom Gene Caller's extra_annotations.tsv is merged into raw-annotations.tsv ([fa1ca73](https://github.com/BortonWrightonLabs/DRAM/commit/fa1ca737338bb177732734324715197b73cc9632))

  A custom Gene Caller may write OUT/extra_annotations.tsv: query_id,
  input_fasta and any new columns, for its genes and for features its .faa
  lacks (tRNAs, CRISPRs: such rows have no sequence or hits). No prefix
  rule; its columns may not repeat raw-annotations.tsv's.

  The gene_caller check requires the key columns and input_fasta values
  naming genomes in the batch, and passes the file on. With --annotate,
  MERGE_EXTRA_ANNOTATIONS (check_hook.py gene_caller_extra) concatenates
  every batch's file and outer-joins it by gene into raw-annotations.tsv
  right after combine, before after_combine Hooks, reusing the
  after_combine merge_extra. It replaces the published raw-annotations.tsv.


- --functions passes custom rule functions to Refine ([3a237ec](https://github.com/BortonWrightonLabs/DRAM/commit/3a237ece8a44eb666c69b5f13820659115fc30b4))

  dram-rules could load user rule functions with --functions, but DRAM had no
  way to give it them: a custom sheet calling one failed. The files are staged
  into REFINE, so they work in Docker and Apptainer.

  The synthetic fixture test adds a sheet whose rule calls a custom function
  (its value is in the baseline), and a new test checks that a functions file
  that fails to load stops the run with dram-rules' error.


- After_refine Hook Point, and Hooks' own files in OUT/extras ([d294d9f](https://github.com/BortonWrightonLabs/DRAM/commit/d294d9ff875f5d51bc465fc81e27338d9b66548b))

  A Hook may write anything under OUT/extras/. The check reads none of it;
  once the Hook's other files pass, DRAM publishes it under
  HOOKS/<Hook Point>/<Hook name>/[<genome or database>/]. Nothing
  downstream reads it, so the next Hook still gets the Hook Point's files.

  after_refine is a fourth Hook Point, after Refine. IN holds Refine's
  folders as published (SUMMARIZE/, VISUALIZE/, TRAITS/). The Hook must
  give back every file under its folder, and new tables go in
  OUT/extras. The last Hook's folders replace Refine's. If no refinement
  step runs, a Hook at after_refine is a usage error.

  REFINE now outputs and publishes its folders whole (out/*), not file by
  file (out/**): the folders are after_refine's IN, and Nextflow publishes
  only the folder when an output has both.

  HOOK no longer publishes its unchecked OUT to HOOK/OUT through the
  default publishDir; CHECK_HOOK publishes what passes.


- --fasta_column picks the column Refine reports per ([8ac4322](https://github.com/BortonWrightonLabs/DRAM/commit/8ac432274eec4b75218ee1bdd5e4fca8fde0d231))

  --fasta_column names an annotations column for Refine's tables to
  report per in place of the genome, such as a contig column, for
  per-contig tables. Only Refine uses it; DRAM still keys annotations by
  genome (CONSTANTS.FASTA_COLUMN). With it set, Refine gets no tRNAs,
  which DRAM collects per genome and which would otherwise appear as
  genome-named columns beside the chosen column's values.

  DRAM now passes --fasta_column to dram-rules only when the param is
  set. Without it, dram-rules picks input_fasta, fasta or sample as
  before, so DRAM1-style annotations still work.

  Bumps bin/rules for dram-rules' "a --fasta_column the user names never
  falls back", so a column the annotations lack stops the run instead of
  quietly reporting per genome.


- Scaffold_length in raw-annotations.tsv ([68ad772](https://github.com/BortonWrightonLabs/DRAM/commit/68ad7725b8dac3b37b74957aae2e1a52d7d1a18e))

  Each gene's contig length, read from the FASTAs genes were called on
  (after --min_contig_len and --rename), so Hooks and rule sheets that
  need it, such as DRAM-v's F flag and per-contig stats, don't need the
  FASTAs pointed at again. Only with --input_fasta: --input_genes and
  --annotations runs have no contigs.


- An after_combine Hook may need the run's contigs ([ca42383](https://github.com/BortonWrightonLabs/DRAM/commit/ca4238369b2abf4207d6a2fe28e8dd87202eeec4))

  needs: ['fastas'] links the contigs DRAM called genes on into FASTAS/
  as <genome>.fa, so a Hook that reads sequences gets them from the run
  instead of an Extension param repeating --input_fasta. Only Hooks that
  ask stage them. Asking for them without --annotate and --input_fasta
  stops the run before it starts.


- Hooks may need genes, GFFs and RNAs, at after_refine too ([70cc95d](https://github.com/BortonWrightonLabs/DRAM/commit/70cc95dabaf5f3037d9351e8d99bfb1e79f60ba5))

  needs grows from ['fastas'] to fastas, genes, gffs and rnas, each linked
  into a folder next to IN, at after_combine and after_refine. One table in
  hooks.nf (hookNeeds) holds each need's folder and when a run has it; a
  Hook needing what the run lacks stops it before it starts.

  Needs are only files DRAM publishes, in their published format, so
  offering them promises nothing new, and intermediate files stay free to
  change.


- --anno_dbs default searches the databases in --default_anno_dbs ([2ffb223](https://github.com/BortonWrightonLabs/DRAM/commit/2ffb223dc5d3cb20bbd8fc860a81818dd7d4a888))

  `all` searches whatever happens to be installed. `default` is a chosen set:
  params.default_anno_dbs in nextflow.config (kofam,dbcan,dram_db, the
  databases most of DRAM2's ecosystems use), which a lab can change in its own
  config. `default,kegg` adds to it.

  - Unlike `all`, a missing database in the set stops the run, and an unknown
    name in --default_anno_dbs stops it with the valid names.
  - --annotate with no database chosen (no --anno_dbs, use_* flag, custom
    database or Custom Search) searches the default set; before, it searched
    nothing.
  - The full_mode profile uses default instead of all.
  - workflows/dram.nf keeps one map of the names --anno_dbs takes and the path
    `all` checks for each.


- --anno_dbs pfam searches Pfam again ([01b7ca6](https://github.com/BortonWrightonLabs/DRAM/commit/01b7ca630220e2af09e73b044cef4068bbc40592))

  DRAM turned Pfam off after MMseqs2 went from 12 to 18: the old Pfam 35 profile
  index gives garbage under 18 (every gene at 100% identity). The search itself
  was intact. --anno_dbs pfam and all now turn it on, as for the other
  databases, and the run no longer stops on --use_pfam.

  pfam_description comes from an optional pfam_descriptions.tsv (id,
  description) next to the profiles, as for a custom database; without it the
  column holds each profile's header, which names a seed sequence, not the family.


- Pfam is searched with HMMER and each family's gathering cut-off ([69af6f5](https://github.com/BortonWrightonLabs/DRAM/commit/69af6f51367c26703bfacf729bdf0dd1f1194fc5))

  On 10 genomes, MMseqs2's Pfam profiles found 71.5% of the hits Pfam's own
  gathering cut-offs give, and 38 of 144 genes for the commonest transposase
  family. HMMER with --cut_ga is Pfam's definition of a hit; it costs about
  40% of KOfam's search time and 0.5 GB.

  - hmm_search.py --cut_ga searches with each profile's GA lines;
    hmm_parser.py --cut_ga keeps every hit (no coverage filter) and names it
    by accession (PF01609.24), as DRAM v1 and rule sheets do. HMM_SEARCH
    turns both on for pfam. pfam_ids now holds every family that passes.
  - pfam_mmseq_db is now pfam_db: a folder holding Pfam-A.hmm and optionally
    pfam_descriptions.tsv. Pfam was disabled in every release, so there is
    no deprecated alias.
  - Pfam's MMseqs2 special cases (profile search, GPU guard, rounds warning)
    are gone. --mmseqs_sensitivity_rounds_dbs pfam is now an unknown name;
    --hmm_strict_filters_dbs pfam is accepted.
  - Rank D reads pfam_full_bitScore, the HMM path's score column.
  - prepare_databases.py downloads Pfam-A.hmm and derives
    pfam_descriptions.tsv from its DESC lines.


- Pfam carries its release in version.txt, checked against pfam_version ([6ad8610](https://github.com/BortonWrightonLabs/DRAM/commit/6ad86101603962d89af83c16bd01cdd8bc630a68))

  pfam_version is 39.0, Pfam's own release number. prepare_databases.py
  downloads Pfam.version.gz alongside the profiles and writes the release
  into hmm/version.txt, so the label comes from EBI, not a hand-typed date.
  The mini database carries it too.

  The check itself (checkDBVersion for every built-in database) is on
  feat/db-versions; until that merges, pfam_version is not read.


- Ext.cut_ga gives any HMM database its profiles' gathering cut-offs ([97f535f](https://github.com/BortonWrightonLabs/DRAM/commit/97f535f50a12b1f43eebf4663b4c8a844abd15d6))

  Databases whose profiles carry GA lines (TIGRFAM, NCBIfam, a Pfam subset)
  can now be searched as Pfam is: a config sets

      withName: HMM_SEARCH { ext.cut_ga = { db_label == 'myhmms' } }

  and the database keeps every hit that passes its profile's cut-off, with
  no coverage filter, named by accession. Pfam always uses them, so a
  closure that leaves it out can't turn them off. A profile without a GA
  line stops the search with an error naming the profile and ext.cut_ga.

  The test fixture my_gathering.hmm is three mini Pfam profiles under a
  custom name, built by build_mini_dbs.py like the other custom fixtures.


- FeGenie and DRAM DB check their version, as dbCAN does ([0052e73](https://github.com/BortonWrightonLabs/DRAM/commit/0052e7350dc14f72d4abee9453e8ea28e92eaf61))

  A database updated on Globus could be searched by a DRAM that expects the
  old one, or the reverse, and nothing said so. Now any database with a
  params.<db>_version must carry that version in a version.txt in its folder
  (next to it, when its param names a file, as DRAM DB's does); a run that
  searches it stops on a mismatch or a missing file, and the error names the
  param that accepts the copy anyway.

  - checkDBVersion(db_name, db_path) runs for every built-in database as it is
    set up, so only searched databases are checked; dbCAN's check uses it.
  - fegenie_version and dram_db_version are 2026-12-14, when both were updated.
  - dbcan_version_file is gone: the file is always version.txt in dbcan_db.
  - build_mini_dbs.py copies version.txt into the mini databases.


- An HMM profile's own DESC line describes hits its database's sheet doesn't ([312bf03](https://github.com/BortonWrightonLabs/DRAM/commit/312bf03a2b88cff4d2152c6e949c3058aa29508a))

  For every HMM database, built-in or custom. The sheet still wins.


- HMM hits nothing else describes take dram-rules' description ([64fffd8](https://github.com/BortonWrightonLabs/DRAM/commit/64fffd8c30117e46992c53e2f0ce5f12a7b176b2))

  FeGenie, DRAM_DB, Metals and Sulfur have few or no descriptions of their
  own. combine_annotations.py asks dram-rules' load_descriptions, the lookup
  Summarize uses, so DRAM keeps no list of where descriptions come from.
  The dev environment gains lark and xlsxwriter, which dram-rules imports.


- Custom HMM databases publish their sheet's extra columns ([feedccf](https://github.com/BortonWrightonLabs/DRAM/commit/feedccff2af51c055d440f8e6495be88dba22620))

  A column such as a class or category in a custom HMM database's
  descriptions sheet now reaches raw-annotations.tsv as <name>_<column>, as
  it does for MMseqs2 databases. The cut-off columns don't: the search uses
  them up. Built-in HMM databases publish none of theirs by default
  (KOfam's list would add eight).

  ext.extra_columns on HMM_SEARCH turns them on or off per database, for
  example to get VOG's functional category as vogdb_FunctionalCategory.


- Hooks can import dram_rules, the copy Refine runs ([9376e5c](https://github.com/BortonWrightonLabs/DRAM/commit/9376e5c4caab6b86782aeb6e66cfd85a17516bdb))

  A Hook that needs each gene's Gene IDs before Refine had to write its own
  parsing and matching, which drifted from dram-rules'. run_user_script.sh now
  puts bin/rules on PYTHONPATH, so every Hook, Custom Search and Gene Caller can
  import dram_rules without its own install; the default Hook environment has its
  dependencies.


- Raw-annotations.tsv has a contig column, unique across genomes, for --fasta_column ([1920587](https://github.com/BortonWrightonLabs/DRAM/commit/1920587e31b1c78e4652d4763b669c22c8b80e0f))

  BREAKING CHANGE: raw-annotations.tsv has a contig column on --annotate runs. A Hook or custom Gene Caller whose extra_annotations.tsv writes its own contig column now stops the run, as extra_annotations.tsv may not repeat a raw-annotations.tsv column: drop it and use DRAM's, or rename it.



### Rules

- Bump bin/rules to 4a4e33f ([00c3a16](https://github.com/BortonWrightonLabs/DRAM/commit/00c3a1663f43fbab345bdb777de3c73f2143292a))

  dram-rules 05f4c1e..4a4e33f. No command-line option changed. Value and
  snapshot differences, by upstream commit:

  - 02b8f10 (Rule Tiers): visualize and traits tables gain a tier column;
    the built-in traits sheet is tiered. refine_values.py reads tier as
    summary metadata, not a Genome.
  - 9adc08f (TCDB ids): built-in sheets write TCDB IDs with "-", so the
    K... | 2.A.x.y.z-ACC labels are renamed from "_"; their Gene Counts on
    the DRAM1 fixture are unchanged.
  - a340f1a (upper-case KOs): k00018, k00830 become K00018, K00830 with the
    same counts; k08094 merges into the existing K08094 row; the duplicate
    Hydrocarbons k21802 row is dropped, so topic summaries have one row
    fewer.
  - dea3349 (dbCAN subfamilies count toward their family): DRAM1 fixture
    genome_02 GH13;EC:2.4.1.329, GH13;EC:2.4.1.7 and GH13;EC:3.2.1.48 go
    from 4 to 5 (genome_02_scaffold_0271_3 has only GH13_16/18/4 hits);
    synthetic_01 AA3;EC:1.1.99.18 goes from 0 to 1.
  - 651fb35 (*_EC columns read as EC numbers): synthetic_01 EC:6.2.1.25
    and EC:6.2.1.27 go from 0 to 1. The synthetic README drops both gaps.
  - 5536d50 (unmatched mapping rows named): the mapping error test checks
    that the error names the bad row instead of the old wording.

  No allowlist line covered these labels.


- Bump bin/rules; dram-rules writes the published layout itself ([a150670](https://github.com/BortonWrightonLabs/DRAM/commit/a1506705eb52d0885ff270964ab369b7f4c06279))

  dram-rules now writes SUMMARIZE/ and VISUALIZE/ (with TRAITS/ inside
  each) under its output dir (5d4bcc6), so REFINE's publishDir only drops
  the out/ prefix instead of re-sorting each file. The published layout is
  unchanged.

  Value diffs, all in tests/mapping.nf.test (the only run with --mapping):
  - df_genome.tsv and df_sample.tsv in SUMMARIZE/default/ and
    SUMMARIZE/TRAITS/ lose their mean_sample_abundance and
    sample_abundance columns; every other cell is identical (compared
    against the old dram-rules on the same inputs). The abundances are now
    wide tables of their own, df_genome_abundance.tsv and
    df_sample_abundance.tsv (4a3ca1a). Row counts are unchanged here:
    OWC's rules had no split rows.
  - No other snapshot or baseline value changed.

  Other upstream changes DRAM users see, documented in usage.md:
  - a --viz_custom sheet named TRAITS is a usage error with --traits
    (5d4bcc6)
  - custom sheets keep their own label column in tables and heatmaps
    (58f9b44)
  - saved heatmaps carry the sheet's title (5b27d5d)

  No dram-rules option was added, renamed or removed.

  BREAKING CHANGE: with --mapping, SUMMARIZE/<sheet>/df_genome.tsv and
  df_sample.tsv no longer carry the abundance columns, and a rule gets one
  row rather than one per distinct abundance; read the abundances from
  df_genome_abundance.tsv and df_sample_abundance.tsv.


- Bump bin/rules; the CLI names --fasta_column in its error ([82caab4](https://github.com/BortonWrightonLabs/DRAM/commit/82caab4d5e6fbe232cc0cc69fcac7c9991368b07))

  dram-rules' error for a --fasta_column the annotations lack is now
  click's: "Invalid value for '--fasta_column': the annotations have no
  contig column". The nf-test matches the new message.


- Bump bin/rules to 1feec2a, gene groups and abundance from contributing hits ([52e413a](https://github.com/BortonWrightonLabs/DRAM/commit/52e413a8ca5164127bcaf7157eb45ef8cde46a70))

  Brings in dram-rules #102 to #106:

  - #102, #103: a rule can count a Gene ID only in named annotation columns,
    `fegenie_id@MtrA` or `fegenie_id+iron_id@[...]`.
  - #104: `--split_column` names the separator of a column holding several
    Gene IDs. DRAM adds no param; usage.md shows it through REFINE's ext.args.
  - #105: `{K1 & EC:1.2.3.4}` holds when one gene satisfies everything inside.
  - #106: at the genome and sample levels, abundance sums only the hits that
    made a rule true.

  No test baseline changed: they hold Gene Counts, Presence and Coverage, which
  these commits leave alone, and no mapped-abundance table is recorded.

  BREAKING CHANGE: with --mapping, a rule's Sample Abundance and Mean Sample
  Abundance leave out hits of alternatives that are false, and a coverage rule's
  abundance is no longer scaled by its coverage, so numbers differ from earlier
  releases. `gene_ids_present` names only the Gene IDs that made the rule true.

  BREAKING CHANGE: in a custom rule sheet, `x@id` always names an annotation
  column. One the annotations lack omits the rule (only that part inside
  `a | b`) with a warning, where the qualifier used to be ignored.


- Bump bin/rules to 07379ef, cluster(), @id_parser and parentheses-only rules ([bcff5a5](https://github.com/BortonWrightonLabs/DRAM/commit/bcff5a55a1289e7b25fd469257feda5969a1c656))

  Brings in dram-rules #107 to #111:

  - #107: the package is now named dram-rules; the command and imports don't change.
  - #108: `[...]` in a rule is an error that names the fix, `(...)`. The custom
    sheet in the tests used it.
  - #109: descriptions for 19 FeGenie profiles.
  - #110: `dram_rules.rules_api` reads and matches Gene IDs as Refine does, and
    an `@id_parser` in a --functions file says how to read a custom column.
  - #111: `cluster(width, genes, n, mode)` holds when genes sit near each other
    on a contig. Sheets that use it also get df_genome_genes.tsv, and
    df_sample_genes.tsv with abundances.

  No command-line option was added or renamed, and no test baseline changed.

  BREAKING CHANGE: custom rule sheets must group with parentheses: write
  `at_least(2, (A, B, C))` and `(A | B) & C`, not `at_least(2, [A, B, C])` and
  `[A | B] & C`.


- Bump bin/rules to 9d2037e for the Rule Sheet Python API and DRAM-v descriptions ([5c5a91e](https://github.com/BortonWrightonLabs/DRAM/commit/5c5a91efb665b0c5a78fa25a5465d5cfde528a9d))

  dram-rules c772bf0 adds descriptions for 32 Gene IDs in the DRAM-v
  heatmap. ca35449, f692bf2, c3cf060 and d084f2d let Hooks import built-in
  functions, compile and evaluate Rule Sheets, and use named row filters
  as Polars expressions.

  The CLI options, OWC snapshot and Refine value baselines are unchanged.

  BREAKING CHANGE: 5f02f32 removes dram_rules.rule_parser.functions.
  Import built-in functions from dram_rules.rules_api instead.


- Bump bin/rules to bb1c897 so Refine doesn't search contig for Gene IDs ([28719f4](https://github.com/BortonWrightonLabs/DRAM/commit/28719f4410bbda881f2283f9e150b94ce6eaebd3))

  dram-rules 642aafb leaves contig and scaffold_length out of the columns searched for Gene IDs; a rule naming contig@ or scaffold_length@ is an error.



### Bug Fixes

- VOG hits get their descriptions, from VOGdb's annotations sheet ([3400b11](https://github.com/BortonWrightonLabs/DRAM/commit/3400b11cc3842456e70d0c6184b37527a68ac8e1))

  params.vog_list has pointed at vog_annotations_latest.tsv.gz since VOG was
  added, but nothing passed it to the search, so vogdb_description was never
  written. A database folder without the file is searched as before.


- CAMPER MMseqs2 hits count under their accession, and only from B rank up ([f48b3c9](https://github.com/BortonWrightonLabs/DRAM/commit/f48b3c9c6dd2f1bf2eabe0f9aad1ea8d38b37444))

  A hit's target is named D00018;CarA. With an older CAMPER score table the
  hit got no rank or description and matched no rule; with the current one it
  counted however weak it was. Now camper_mmseqs_id holds the accession
  (D00018), and hits below their target's B rank are dropped, as HMM hits are.

  The B rank cut-off applies to any MMseqs2 database whose table has A_rank
  and B_rank: CANT-HYD, and custom databases. Targets the table doesn't list
  keep their hits, unranked. The redundant camper_mmseqs_ID_for_distillate and
  camper_mmseqs_blast_name columns are gone.

  The synthetic fixture's CAMPER MMseqs2 hit is now in the column and form
  DRAM writes, so Summarize counts it (D00014 in synthetic_02, 0 -> 1).


- A database column that turns from numbers to text no longer stops the combine step ([82259c4](https://github.com/BortonWrightonLabs/DRAM/commit/82259c449c686b50131c89b2ac28f17d938e5751))

  Column types came from a hits file's first 100 rows, so a class column with
  3 there and 3A further down failed to parse.


- A genome's name is stripped from a contig's only as --rename's prefix, with its _ ([e18604e](https://github.com/BortonWrightonLabs/DRAM/commit/e18604e300ccdf6cf6adff991ae680cb4fb1af29))

  S11 in genome S1 was scaffold 1, as was S1_1, so the two shared a scaffold and its length.



### Documentation

- Say PRs land with merge commits unless squashed or rebased ([acfdf54](https://github.com/BortonWrightonLabs/DRAM/commit/acfdf542fc32cf59346691be2ae823fe2754858e))


- How to update a versioned database ([07c347c](https://github.com/BortonWrightonLabs/DRAM/commit/07c347ce3d0a17dfa847ff99e8edf04a1f33e0d7))

  Developer docs for the database version check: write version.txt, bump
  <db>_version in the same PR, rebuild the mini databases, and upload to
  Globus with the release, plus how to version a database that isn't yet.


- How to write an Extension ([be717d6](https://github.com/BortonWrightonLabs/DRAM/commit/be717d661b1356203d0864c88c378290febbc0cd))

  usage.md says how an Extension's config finds its own folder, declares its options, pins DRAM, and how two Extensions' Hooks combine (checked: configs' params.hooks merge by Hook Point, a later list replacing an earlier one).



### Refactor

- Run every MMseqs2 and HMM database through one search call per tool ([#581](https://github.com/BortonWrightonLabs/DRAM/pull/581)) ([091b0f9](https://github.com/BortonWrightonLabs/DRAM/commit/091b0f9c037519872c72543998e77672d02794fb))

  db_search.nf had one workflow alias per built-in database (10 CPU
  MMseqs2, 9 GPU MMseqs2, 8 HMM) and passed each database's path, name,
  label, descriptions sheet, cut-off and flags as separate value inputs.
  Nextflow runs each alias once, so a list of databases of any length
  (user databases, next) couldn't fit.

  Each database is now a row, added with addMmseqs or addHmm only when
  it's searched, and all rows of a tool run through one call: CPU
  MMseqs2, GPU MMseqs2, HMM. MMSEQS_SEARCH, MMSEQS_SEARCH_GPU and
  HMM_SEARCH take the row in their input tuple, emit the label with their
  outputs, and tag each task with it ("kegg: sampleA"). DB_CHANNEL_SETUP
  is replaced by requireDb(), with the same missing-database errors.
  db_search.nf goes from 670 to 296 lines.

  Outputs are unchanged: the pr nf-test snapshots pass as recorded, and a
  -profile gpu run on the mini databases (CAMPER and UniRef on GPU,
  CANT-HYD MMseqs2 on CPU, KOfam/CAMPER/CANT-HYD HMM) writes the same
  raw-annotations.tsv as dev, e-values included.

  BREAKING CHANGE: per-database process selectors such as
  withName: '.*:MMSEQS_KEGG:SEARCH_LARGE' no longer match. Select the
  shared workflow (.*:MMSEQS_SEARCH_WORKFLOW:SEARCH_LARGE) and pick a
  database with a closure on db_name (MMseqs2) or db_label (HMM), using
  delegate.get(...), as docs/usage.md now shows. With --job_array_size
  above 1 an array can mix databases, and its queue is set once for the
  whole array, so one database can't get its own queue; without arrays
  (the default) a queue closure works per task.

  tests/search_batching now runs two MMseqs2 databases through one call
  and checks a queue closure on db_name in place of the MMSEQS_KEGG
  selector; its Slurm array test passes with the databases mixed.


- The Hook needs table is one file, for the docs and the pipeline ([09ad4d4](https://github.com/BortonWrightonLabs/DRAM/commit/09ad4d442ded8eab8d85033092d6932488fb07c0))

  assets/hook_needs.tsv says what each need is; docs/usage.md includes it
  as is, and hooks.nf reads it for each need's folder and its error
  message. When a run has a need stays code (hookNeedChecks), and a need
  in one but not the other stops every run, so the two can't drift.


- A Hook need's run condition lives only in assets/hook_needs.tsv ([e7bf989](https://github.com/BortonWrightonLabs/DRAM/commit/e7bf98994fc114120c81ff3444e9f02fc666028c))

  hookNeedChecks() said in Groovy what the TSV's "The run needs" column said
  in prose; a changed condition in one would not have failed. The TSV now
  lists the params a need needs all of and one of, and hooks.nf builds the
  check and the error message from them. A param the TSV names that DRAM
  doesn't have stops every run.



#### Internal

Changes to code most users don't run directly; no change to how DRAM is used.

- One shape for the user-script checks and runners ([dcb49fe](https://github.com/BortonWrightonLabs/DRAM/commit/dcb49fe6025b64ef68cb10968e2a4e26b2bc1e4e))

  bin/check_hook.py: each check returns (outputs, problems) and main writes
  the outputs once; file_problems() and lacks() replace the per-check
  file-set and key-column code, and a MODE table replaces the if/elif
  dispatch and the error labels. The unit tests pass unchanged.

  bin/run_user_script.sh runs a Hook, Custom Search or custom Gene Caller
  the one way (#! check, copy, empty OUT), replacing three inline copies.

  CHECK_HOOK takes the script's name in its input tuple, so one call serves
  several Custom Searches: CHECK_CUSTOM_SEARCH becomes its alias, like
  CHECK_GENE_CALLER, and its own process goes.

  The gene-calling image's URIs go back into CALL_GENES's and
  CUSTOM_GENE_CALLER's container lines: modules keep their URIs inline
  (container-tags ticket), where a tag-updating hook can rewrite them.



### Testing

- Share runs between the Hook, Custom Search and Gene Caller nf-tests ([e9f2af1](https://github.com/BortonWrightonLabs/DRAM/commit/e9f2af1216916cd598331fbeb0acb0f05454a58b))

  The PR gate ran a Nextflow pipeline per test; tests that need the same
  kind of run now share one, with their assertions kept:

  - hooks: after_combine order + extra_annotations.tsv in one run (extra
    now annotates scaffold_0001_2, as scaffold_0001_1 is dropped); after_call
    + after_search in one OWC run; the after_call ".faa only" failure goes,
    as it tested the same CHECK_HOOK stop as the after_combine one and its
    rule is unit-tested (drop_gene.py loses --faa-only).
  - custom_search: hits + an after_search Hook naming the search.
  - custom_gene_caller: genes + extra_annotations.tsv.

  49 -> 44 tests, 1034 s -> 916 s locally.


- --fasta_column test on the synthetic annotations ([a181416](https://github.com/BortonWrightonLabs/DRAM/commit/a1814161a6939415b570350ee91a67297dacd956))

  Summarize over the DRAM1 fixture's hundreds of scaffolds took 102 s in
  CI. The synthetic annotations' two scaffolds take about 25 s. The test
  keeps the DRAM1 fixture's tRNAs: they are named for its genomes, so if
  Refine got them, a genome_01 column would appear (checked by passing
  them: the test fails).


- A mini Pfam profile database for the PR gate ([32c42e8](https://github.com/BortonWrightonLabs/DRAM/commit/32c42e82b0662033cd26075f3bf51e2e51cd390c))

  build_mini_dbs.py keeps MMseqs2 profile databases as profiles: a FASTA can't
  hold them, so they are cut with createsubdb. msa2profile writes no .lookup, so
  the accessions come from the headers. The mini holds OWC's top 5 Pfam 39
  profiles per gene plus 3 decoys (26), and their pfam_descriptions.tsv rows.


- The mini Pfam database holds HMMs chosen by gathering cut-off ([13a6a07](https://github.com/BortonWrightonLabs/DRAM/commit/13a6a076051dfcff481ee3a3cb6fb06069e6523f))

  Pfam moves to HMMER, so the mini database is a subset of Pfam-A.hmm, not
  MMseqs2 profiles. build_mini_dbs.py selects each OWC gene's top 5 families
  that pass their gathering cut-offs, plus 3 decoys (41 profiles), and keeps
  them by accession, which pfam_descriptions.tsv is keyed by. The MMseqs2
  profile-database code it replaces is gone.


- Give the search batching test's HMM rows the extra_columns field ([1828aaf](https://github.com/BortonWrightonLabs/DRAM/commit/1828aaf7d8a2d528b7b6db453a7147a6a12a2e66))


- The OWC snapshot has the contig column ([d96a624](https://github.com/BortonWrightonLabs/DRAM/commit/d96a624f27d0221889929deafa5d24d729d9b563))

  Each raw-annotations row gains contig, which also changes the rows' sorted order; no other value changes.



### Build

- Pixi run docs builds the docs as Read the Docs does ([4a3f670](https://github.com/BortonWrightonLabs/DRAM/commit/4a3f67025e74bd61aafa364b47fbf499161a3e1d))

  A docs environment (sphinx, myst-parser, sphinx_rtd_theme, nf-core for
  the params page), separate from the test environment, whose packages it
  leaves unchanged. docs/params_doc.md is generated, so ignored.



### Miscellaneous Tasks

- Drop the PR title check ([ffea696](https://github.com/BortonWrightonLabs/DRAM/commit/ffea696ef5d96cbe82afc74a33e19846257a3cd8))

  PRs land with merge commits, so the changelog reads the branch's commits, not the PR title. Commits without a conventional message (version bumps, lint fixes) are left out of the changelog on purpose, so they aren't checked either.


- Split the nf-tests into two parallel shards per engine ([9d33cd3](https://github.com/BortonWrightonLabs/DRAM/commit/9d33cd305be70b0fa8b7072ebdb6d66b2bf2e29d))

  The PR gate's nf-tests had grown to ~17 min per engine. Each engine now
  runs two jobs, nf-test --shard i/2 (round-robin over the test list), and
  pytest runs once, on shard 1. No required status checks name the old
  jobs.


- Pytest in its own job, nf-tests in 3 shards per engine ([c2234d7](https://github.com/BortonWrightonLabs/DRAM/commit/c2234d780d12bdc83554db4291b0d1eab0b95645))

  pytest needs no container engine, but ran on shard 1 of each engine:
  twice per PR, adding ~2 min to those shards. It now runs once in its own
  job. The nf-tests split into 3 shards per engine instead of 2 (12-14 min
  per shard on #595's run, each with ~30 s setup and ~2 min of image
  pulls).



## 2.0.0-beta47 - 2026-12-16

[9401a32](https://github.com/BortonWrightonLabs/DRAM/commit/9401a328e5650adbea7536063cc4eb54035d66b7)...[b17ece3](https://github.com/BortonWrightonLabs/DRAM/commit/b17ece35ff17dfaac90b3bce464de0fdeabd9fad)

### Highlights

A small rules update (#580):

- pull needed columns from helper functions automatically, reducing need for `rules_options` helper column
- probable-iron-reduction is reported for annotations with only KOfam
  descriptions or KEGG descriptions.
- Phototroph All Types matches 5 more Gene IDs, adding 20 rows to the
  ecosystem summary.

### Rules

- Bump dram-rules for derived rule columns and phototroph aliases ([#580](https://github.com/BortonWrightonLabs/DRAM/pull/580)) ([b17ece3](https://github.com/BortonWrightonLabs/DRAM/commit/b17ece35ff17dfaac90b3bce464de0fdeabd9fad))

  * rules: bump dram-rules for derived rule columns and phototroph aliases

  Moves bin/rules from 766f62b to 05f4c1e. No command-line option changed.

  - 007c025 ([#84](https://github.com/BortonWrightonLabs/DRAM/pull/84)): each rule's needed annotation columns are derived from
    the rule. A rule missing one is left out with a warning instead of
    stopping the run, and the shipped sheets drop all_columns_present.
    NitrateReductaseFilter now also reads kofam_description, so
    probable-iron-reduction is reported for annotations with only KOfam
    descriptions. OWC has those, so the trait now appears there (false
    for both genomes): +1 row in the wide TRAITS tables and +2 in the
    vertical ones (one per genome).
  - 4232be4 ([#85](https://github.com/BortonWrightonLabs/DRAM/pull/85)): negated row filters keep rows with empty cells, and
    NaN from rule functions is rejected. No fixture changes: hemeCount
    stays false on OWC, and DRAM passes no --functions.
  - 05f4c1e: PhototrophAllTypes also matches @Phototroph-Oxygenic and
    @AnoxygenicTypeIPscASubtype, adding 5 Gene IDs (K02703, K02706,
    K02689, K02690, K08940). The ecosystem summary gains 5 rows each in
    ag, bgc, eng_sys and gut (gut through @Fermenter ->
    @NegativeForFermenter), 20 in all. aquatic already listed the 5 and
    only adds "Phototroph All Types" to their rule column.

  Re-recorded tests/owc_pr.nf.test.snap and tests/mapping.nf.test.snap.
  Value checks passed unchanged, so no Gene Count, Presence or Coverage
  moved and no allowlist line went stale.

  docs/usage.md now says where the omitted-rule warning goes, since a
  misspelled column in a custom sheet now drops its rule instead of
  failing the run.

  * docs: include dram-rules' own rule docs instead of a copy

  docs/rules_parser.md was a hand-kept copy of dram-rules' page. It had
  already drifted (it still named --trait_rules_tsv and linked dram-viz),
  and after #84 it told users to add all_columns_present. The page now
  includes bin/rules/docs/rules_parser.md, along with rule_functions.md
  and custom_rule_functions.md, which it links to. That way the docs
  always match the dram-rules commit DRAM ships. Read the Docs now
  checks out submodules so the includes resolve.



## 2.0.0-beta46 - 2026-12-15

[26be17e](https://github.com/BortonWrightonLabs/DRAM/commit/26be17e6683f8e02ada031e0c720fe4c507e48c8)...[78cba25](https://github.com/BortonWrightonLabs/DRAM/commit/78cba2507f8e65efdebb3fcb39135034e14ad15e)

### Highlights

Faster runs that ask for less: the main change in this release.

- MMseqs2 searches each batch of genomes at once, loading the database index
  once per batch instead of once per genome. On the HPC KEGG benchmark, wall
  time was 18-21% lower with identical hits. The separate per-genome
  MMSEQS_INDEX step is gone (#557).
- Each search task asks for memory and time sized by its database and genome
  size, and a retry grows only what ran out (#560). A batch of 25 small
  genomes on KEGG now asks for 26 h instead of the 168 h cap.
- dbCAN skips its DIAMOND search, which DRAM never read: 15% less CPU and wall
  time and half the peak memory (~3 -> ~1.5 GB), with identical results
  (#571). It also runs on its own job's CPUs instead of every core on the
  node, using 30% less CPU per task (#561), and asks for memory by genome
  size instead of a flat 36 GB.
- HMMER streams profiles instead of loading them all: KOfam peak memory
  4.4 -> 1.4 GB on one genome (#559).
- Gene calling asks for 1 CPU instead of 4 (it used 1.01 CPUs median over
  19,334 tasks), with a time limit that grows per genome: a batch of 25 small
  genomes asks for 7 h 15 min instead of 100 h (#567).
- Small runs are split into smaller batches, so their tasks run side by side
  instead of one batch holding up the run (#573).

Breaking changes to outputs and options:

- Refine's tables are published under `SUMMARIZE/` and its heatmaps under
  `VISUALIZE/`; the top-level `TRAITS/` folder is gone (#574).
- CAMPER and CANT-HYD's MMseqs2 and HMM searches have their own columns
  (#565).
- Searches request memory from their database's size: KEGG asks for
  ~206 GiB (measured peak 179) and UniRef ~411 GiB instead of 36 GB, and the
  default `--max_memory` is now 512 GB. On a smaller machine, set
  `--max_memory`: a search whose index doesn't fit fails in seconds and says
  how much it needs (#560).
- `MMSEQS_INDEX` and its published per-genome query databases are gone
  (#557).

New:

- Summarize reports Gene Abundance per sample with `--mapping`, ecosystem
  summaries included, and `--use_rgi` is no longer hidden: CARD and RGI hits
  now match the antibiotic resistance rules (#578).
- Stricter carbon fixation rules: fewer genomes call CO2 fixation (#578).

### Features

- MMseqs2 runs one search per batch; drop MMSEQS_INDEX ([#557](https://github.com/BortonWrightonLabs/DRAM/pull/557)) ([77cf070](https://github.com/BortonWrightonLabs/DRAM/commit/77cf070d3708fdaccde6e60eae1c59931c1a4dd2))

  * feat: MMseqs2 runs one search per batch instead of one per genome

  Each MMseqs2 search task now builds one query database from all the
  protein FASTAs in its batch (`mmseqs createdb a.faa b.faa ...`), runs a
  single search, and splits the hits back per genome using convertalis'
  qsetid column (bin/split_mmseqs_batch.sh). The target index is loaded
  once per batch rather than once per genome. CPU and GPU search modules
  both change.

  E-values depend only on the target database, so hits are the same as
  searching each genome on its own; only row order within a file can
  change. On the HPC KEGG benchmark (15 genomes, 53,980 genes) merged and
  per-genome best hits were identical (0 lost, 0 gained, 0 KO changes),
  with wall time 18-21% lower. On the laptop GPU path (MEROPS, CAMPER,
  CANTHYD), --search_batch_size 1 and 2 published identical outputs.

  search_batch_size still defaults to 1, so a default run does one search
  per genome as before; larger batches now share one search.

  * feat!: drop MMSEQS_INDEX and its published per-genome query databases

  MMseqs2 searches now build their own query database per batch, so
  nothing reads MMSEQS_INDEX's output any more. It was a separate task per
  genome (~0.2 min of work, ~0.4 min of Slurm queue on the HPC trace) on
  the path to every MMseqs2 search, and its only other effect was to
  publish ANNOTATE/MMSEQS2/<genome>.mmsdb*.

  Removes the module, its publishDir block, the index_mmseqs flag in
  DB_CHANNEL_SETUP (it only gated this call), and the .mmsdb entries from
  the OWC snapshot.

  BREAKING CHANGE: ANNOTATE/MMSEQS2/<genome>.mmsdb* (the per-genome
  MMseqs2 query databases) are no longer published. Rebuild one with
  `mmseqs createdb <genome>_called_genes.faa <genome>.mmsdb` if needed.


- Opt-in MMseqs2 sensitivity rounds (--mmseqs_sensitivity_rounds_dbs) ([#558](https://github.com/BortonWrightonLabs/DRAM/pull/558)) ([002a9de](https://github.com/BortonWrightonLabs/DRAM/commit/002a9dee4697622906d41cfdb480dee6f5bea9fc))

  * feat: opt-in MMseqs2 sensitivity rounds (--mmseqs_sensitivity_rounds_dbs)

  `--mmseqs_sensitivity_rounds_dbs kegg,uniref` searches the listed MMseqs2
  databases in rising sensitivity rounds (`--start-sens 1 --sens-steps 3
  -s 5.7`): genes that find a hit at low sensitivity stop there, and only
  the rest go on to the more sensitive rounds, ending at today's -s 5.7.
  The default, `none`, leaves every search as it is.

  On the HPC KEGG benchmark (15 genomes, 53,980 genes, merged search) this
  cut CPU time 7-8x (48,192 s -> ~6,200 s). About 32 of 52,660 annotated
  genes (0.06%) changed: 23 near-cutoff hits lost (none with a KO), and of
  9 KO changes, 3 KOs lost, 4 marginal KOs gained and 2 swapped for a
  related KO. Rounds can only make a best hit weaker, never stronger.

  - CPU searches only. A listed database that runs on GPU, Pfam (a profile
    search), or one not in --anno_dbs is skipped with a warning. An
    unknown name stops the run, listing the valid names.
  - DB_SEARCH decides per call whether a search runs in rounds and passes
    a boolean `sensitivity_rounds` input through MMSEQS_SEARCH_WORKFLOW to
    MMSEQS_SEARCH, where the typed name (canthyd) and db_name (cant_hyd)
    sit side by side.
  - The flags live in one place, `ext.sensitivity_rounds_args` on
    MMSEQS_SEARCH in conf/modules.config, so advanced users can change the
    rounds per database (a closure can read db_name). A search that should
    run in rounds but finds it empty fails with a clear message.
  - `ext.args` on MMSEQS_SEARCH now adds any other `mmseqs search` options
    for non-Pfam databases (for example `--split 0 --split-memory-limit
    34G` for a low-memory KEGG search). MMseqs2 rejects a repeated flag
    (`Duplicate parameter`), so the two keys can't silently override each
    other.
  - db_search.nf now has one list of MMseqs2 database names and one
    parser for comma-separated database options; the two copies of the
    --mmseqs_gpu_exclude_dbs parsing read from them (behaviour unchanged).

  * docs: cite the MMseqs2 user guide for sensitivity rounds

  The guide's "How to find the best hit the fastest way" recommends
  --start-sens/--sens-steps for best-hit searches (4-10x faster, small
  chance of missing the best hit, less with --start-sens 4). The override
  example now uses --start-sens 4 for KEGG.


- Size search tasks by their database; retries and time limits grow only what's needed ([#560](https://github.com/BortonWrightonLabs/DRAM/pull/560)) ([03e3bb2](https://github.com/BortonWrightonLabs/DRAM/commit/03e3bb2338069e1c7aa8b1b8aa364c81f8d391ff))

  * feat!: size HMM and MMseqs2 searches by their database

  Search tasks now get the target database's size (the MMseqs2 .idx when
  present) alongside the genome's class, and derive CPUs and memory from it:
  - MMseqs2 memory is the index size + 1 GB per CPU + 4 GB. KEGG asks for
    ~206 GiB (measured peak 179) instead of 36 GB; small databases ~5-9 GB.
  - HMM memory is 4/8/32 GB by genome class (pyhmmer streams the profiles).
  - Small databases (under 4 GiB) get 1 (HMM) or 2 (MMseqs2) CPUs.

  MMseqs2 judges memory from the machine, not the job, and with an index
  larger than the job it thrashes until the time limit. The search now checks
  task memory against the index first and fails in seconds with the size
  needed. Databases without an index get --split-memory-limit so MMseqs2
  splits the search to fit.

  The default --max_memory rises from 200.GB to 512.GB so UniRef's ~411 GiB
  request fits.

  Job arrays: Nextflow evaluates an array job's request without task inputs,
  so search arrays request the --max_* caps (as they effectively did before,
  since resource_class was empty there); each task still sizes itself.

  * feat: search retries grow only the resource that ran out

  A failed search used to retry with double CPUs, memory and time, whatever
  ran out. Search tasks now read the failed attempt (task.previousTrace):
  memory doubles after exit 137 (killed, usually out of memory), time doubles
  after 140 or 143 (time limit), and CPUs stay the same. Other retried exits
  (104, 125, ...) retry with the same request. Other labels are unchanged.

  * feat: search time limits grow with batch size from a fixed base

  Search time was 8/16/168 h x search_batch_size, so a batch of 21 small
  genomes already asked for the 168 h cap. It is now 1 h + 1/2/24 h per
  genome by class x search_batch_size, and a quarter of that for small
  databases: a batch of 25 small genomes on KEGG asks for 26 h. The rates
  are generous (KEGG measured ~9 min per genome) until measured rates from
  the updated pipeline replace them.


- Opt-in stricter HMMER filters (--hmm_strict_filters_dbs) ([#564](https://github.com/BortonWrightonLabs/DRAM/pull/564)) ([78effb6](https://github.com/BortonWrightonLabs/DRAM/commit/78effb6d55c75be8ad9f41d863df6abfe1166f5f))

  `--hmm_strict_filters_dbs kofam` searches the listed HMM databases with
  stricter HMMER filter thresholds (`--F1 0.002 --F2 1e-4`), so fewer
  gene-profile pairs reach the slower Viterbi and Forward stages. The
  default, `none`, leaves every search as it is.

  On 3 genomes (4,845 genes with a KO), 6 threads, KOfam:
  - --F1 0.005: 10% less CPU; 4 KOs lost, 1 changed
  - --F1 0.002 --F2 1e-4 (this option's default): 20% less CPU; 6 lost, 1 changed
  - --F1 0.001 --F2 1e-5 --F3 1e-6: 26% less CPU; 7 lost, 1 changed
  No KOs gained; peak memory unchanged.

  - Any HMM database searched by bin/hmm_search.py can be listed; only
    KOfam is measured. dbCAN runs its own search and isn't affected. An
    unknown name stops the run, listing the valid names; a listed database
    not in --anno_dbs is skipped with a warning.
  - The thresholds live in one place, `ext.strict_filters_args` on
    HMM_SEARCH in conf/modules.config, so they can be changed per database
    (a closure can read db_name).
  - bin/hmm_search.py takes --F1/--F2/--F3 and passes them to pyhmmer.


- Give CAMPER and CANT-HYD's MMseqs2 and HMM searches their own columns ([#565](https://github.com/BortonWrightonLabs/DRAM/pull/565)) ([07bc0c8](https://github.com/BortonWrightonLabs/DRAM/commit/07bc0c8a51d1593530e9a9e5d2c1edeb906dfde6))

  CAMPER and CANT-HYD are each searched twice, with MMseqs2 and with HMMs,
  and both searches wrote the same `camper_*` / `cant_hyd_*` columns. The
  combine step kept whichever hit it met first, which varied from run to
  run, so a gene's `camper_id` could come from either search.

  Each search now takes a label that names its output files and columns,
  separate from the database file name:

  - CAMPER: `camper_mmseqs_*` (MMseqs2) and `camper_hmm_*` (HMM)
  - CANT-HYD: `cant_hyd_mmseqs_*` and `cant_hyd_hmm_*`
  - every other database keeps its columns

  DB_SEARCH stops the run if two searches share a label, so this can't
  recur when databases are added.

  - MMSEQS_SEARCH and MMSEQS_SEARCH_GPU take `db_label` after `db_name`;
    `db_name` still picks the database file (`${db_name}.mmsdb`).
  - HMM_SEARCH's `db_name` input, which only ever named its output, is now
    `db_label`; an `ext.strict_filters_args` closure reads `db_label`.
  - dram-rules reads any annotation column, so summaries are unchanged.

  BREAKING CHANGE: raw-annotations.tsv has no `camper_*` or `cant_hyd_*`
  columns any more; read `camper_mmseqs_*`/`camper_hmm_*` and
  `cant_hyd_mmseqs_*`/`cant_hyd_hmm_*`. Per-genome MMseqs2 files are
  renamed to match (`*___mmseqs_camper_mmseqs.tsv`, ...).


- Skip dbCAN's DIAMOND search, which DRAM doesn't read ([#571](https://github.com/BortonWrightonLabs/DRAM/pull/571)) ([5bc0ebf](https://github.com/BortonWrightonLabs/DRAM/commit/5bc0ebf504737c7101974350e6f7d2fecfeef619))

  * feat: skip dbCAN's DIAMOND search, which DRAM doesn't read

  DRAM reads only dbCAN's two HMM result files (dbCAN and dbCAN-sub), so
  normal runs now pass --methods hmm,dbCANsub. On 6 genomes this cut
  dbCAN's CPU and wall time by 15% and its peak memory from ~3 GB to
  ~1.5 GB, with identical HMM result files.

  The published overview.tsv no longer lists genes only DIAMOND found, and
  its "Recommend Results" column changes for a few genes, since it counts
  how many methods agree. --save_cgc runs keep all three methods, because
  dbCAN's gene-cluster and substrate steps build on them.

  * perf: size dbCAN's memory by genome size instead of a flat 36 GB

  dbCAN came from an nf-core module labelled process_medium, so every task
  asked for 36 GB. It peaked at 1.3-1.5 GB without DIAMOND and 2.8-6 GB with
  it (--save_cgc) on small genomes, and at 7 GB across 11,730 tasks on the
  lab cluster. Its tasks now carry the called proteins' resource class in
  meta, and request 8 / 16 / 32 GB for small / medium / large, doubling on
  retry. Medium and large are unmeasured.


- Small runs get smaller batches, so their tasks run side by side ([#573](https://github.com/BortonWrightonLabs/DRAM/pull/573)) ([5690161](https://github.com/BortonWrightonLabs/DRAM/commit/5690161e48f827fb55bc3c872349f54b2347b4f7))

  With the default batch size of 10, a 15-genome run made two KOfam tasks
  (10 + 5 genomes) and used 12 of 48 CPUs; the 10-genome task alone took 65 min
  of the run's 1h 22m, against 48 min for v2.0.0-beta40's one task per genome.

  packBatches() now makes at least batch_size batches until that means one
  input each, and splits inputs evenly: 1-10 inputs run one per task, 15 run in
  8 tasks of 1-2, 50 in 10 of 5, and 100 or more in batches of 10 as before.
  It applies to gene calling, RNA and search batching alike.


- Publish Refine's tables under SUMMARIZE/ and heatmaps under VISUALIZE/ ([#574](https://github.com/BortonWrightonLabs/DRAM/pull/574)) ([78cba25](https://github.com/BortonWrightonLabs/DRAM/commit/78cba2507f8e65efdebb3fcb39135034e14ad15e))

  * feat!: publish traits under SUMMARIZE/TRAITS and VISUALIZE/TRAITS

  Traits are both a summary and a visualization, so Refine now publishes the
  same traits files in SUMMARIZE/TRAITS/ and VISUALIZE/TRAITS/ instead of a
  top-level TRAITS/ folder. With --traits_custom, the per-sheet folders sit
  inside each copy. docs/output.md describes the current SUMMARIZE/ and
  VISUALIZE/ layout, which still showed the files from before Refine.

  BREAKING CHANGE: the top-level TRAITS/ output folder is gone. Its files are
  in SUMMARIZE/TRAITS/ and VISUALIZE/TRAITS/ (identical copies).

  Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>

  * feat!: publish Refine's tables under SUMMARIZE/ and heatmaps under VISUALIZE/

  Every .tsv from Visualize and Traits now goes to SUMMARIZE/, in the same
  sheet folder, and VISUALIZE/ keeps only the .html heatmaps. Traits are no
  longer copied into both:

    SUMMARIZE/<sheet>/df_*.tsv      VISUALIZE/<sheet>/heatmap_*.html
    SUMMARIZE/TRAITS/df_*.tsv       VISUALIZE/TRAITS/heatmap_*.html

  The Refine container has no find, so the move uses bash's ** glob.

  BREAKING CHANGE: VISUALIZE/<sheet>/ and VISUALIZE/TRAITS/ no longer hold
  the df_*.tsv tables; they are in SUMMARIZE/<sheet>/ and SUMMARIZE/TRAITS/.
  SUMMARIZE/TRAITS/ no longer has the heatmap.

  * refactor: lay out Refine's published files in modules.config, not in the process

  REFINE now emits dram-rules' own out/{summarize,visualize,traits}/ and a
  publishDir saveAs places each file: tables under SUMMARIZE/, heatmaps under
  VISUALIZE/, traits in TRAITS/. Users can change the layout in their own
  config. The published files are unchanged.

  ---------



### Bug Fixes

- Retry search tasks the local executor kills at their time limit ([#563](https://github.com/BortonWrightonLabs/DRAM/pull/563)) ([fe91536](https://github.com/BortonWrightonLabs/DRAM/commit/fe91536314c0fc4f555588a49413f37f9a3c6d89))

  On the local executor a task over its time limit has no exit code
  (Nextflow records Integer.MAX_VALUE), so the retry rule never matched and
  the run stopped. Retry that case too, and give a search task double the
  time when its last attempt ran the whole limit without an exit code, as a
  Slurm time-limit kill (140/143) already does.


- Key genes on genome + query_id in combine_annotations ([#534](https://github.com/BortonWrightonLabs/DRAM/pull/534)) ([9634f1b](https://github.com/BortonWrightonLabs/DRAM/commit/9634f1b706b860a017d4af33ba57e822b083ddbd))

  * fix: key genes on genome + query_id in combine_annotations

  query_id is not unique across genomes. Per-sample assemblers reuse contig
  names (MEGAHIT k141_*), so without --rename (default false) the same gene id
  occurs in many bins of one run: 163k of 798k ids in a 475-bin run, up to 12
  bins each.

  combine_annotations.py joined the gene table, dbCAN and dbCAN-sub hits onto
  the annotations on query_id alone, and built the gene table as a dict keyed
  by query_id across all FASTAs. A genome's genes picked up other genomes' dbCAN
  hits and coordinates, so raw-annotations.tsv was wrong.

  Genes are now keyed on (input_fasta, query_id). When no ids collide the output
  is byte-identical to before. tests/gene_key gives two genomes a colliding id
  with different hits; the tests fail on the previous code and pass now.

  The original change also fixed distill.py's make_genome_summary; distill has
  since been replaced by Refine (dram-rules), which keeps each hit's genome.

  Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>

  * style: ruff format tests/gene_key

  Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>

  ---------


- Config fails to parse on Nextflow 26 (V2 config parser) ([#521](https://github.com/BortonWrightonLabs/DRAM/pull/521)) ([6d14fc6](https://github.com/BortonWrightonLabs/DRAM/commit/6d14fc694a156d198faa5ee4cb747c219f7b72b4))

  * fix(config): make the config parse under the Nextflow V2 config parser

  DRAM declares nextflowVersion = '!>=24'. On Nextflow 24.10.5 the config
  parses fine, but on 26.04 the pipeline cannot launch at all: config
  parsing fails with 8 errors before the workflow starts.

  The V2 config parser resolves scopes statically and rejects cross-scope
  references that V1 resolved lazily at runtime:

    Error nextflow.config:531:15: `manifest` is not defined
    Error nextflow.config:544:22: `validation` is not defined

  Two constructs trigger it. validation.help interpolates manifest.name,
  manifest.version and manifest.doi from the sibling manifest scope, and
  validation.summary assigns from validation.help.beforeText/afterText.

  V2 also forbids variable declarations in config files ("Variable
  declarations cannot be mixed with config statements"), so a shared `def`
  for the pipeline name is not available as a workaround. The references
  are inlined as literals instead.

  conf/constants.config used a nested closure inside params:

      params { CONSTANTS { FASTA_COLUMN = "input_fasta" } }

  V1 promoted that to a Map. It is switched to an explicit Map literal so
  the shape is a Map under both parsers. Ten modules plus workflows/dram.nf
  read params.CONSTANTS.FASTA_COLUMN, and attribute access is identical on
  either.

  Verified on both parsers: `nextflow config .` exits 0 with no errors on
  26.04 (was 8 errors) and still exits 0 on 24.10.5, so this does not
  regress the supported floor. Diffing the fully resolved config on 24.10.5
  before and after, the only differences are the CONSTANTS representation
  and the two banner changes below. Notably validation.help.afterText is
  byte-identical, confirming the dropped manifest.doi branches always
  rendered empty (doi = '').

  Two user-visible changes, both in banner text:

    - The help and summary banners no longer print the version. Inlining it
      as a literal would duplicate manifest.version and silently go stale at
      the next release, which seemed worse than omitting it. If you want it
      back, the durable place is the Groovy side, where workflow.manifest is
      reachable; that is also where the current nf-core template puts it.
    - validation.summary.beforeText now carries the ASCII banner only.
      Previously it aliased the whole of validation.help.beforeText, which
      also pulled the help-specific prose ("In addition to the parameters
      below...") into the run summary, where it does not apply.

  Happy to change either if the previous behaviour was intended.

  Two related items are deliberately left out, as both are judgement calls
  rather than launch blockers:

    - nf-schema 2.1.1 does not register the `validation` scope under V2, so
      10 "Unrecognized config option validation.*" warnings remain and the
      help/summary customisation is inert there. Fixing that means bumping
      nf-schema, which changes validation behaviour.
    - `boost { cleanup = false }` references a scope from an nf-boost plugin
      that is not in the plugins block, producing one more warning.

  * fix(config): use the current pipeline name in the help and summary banners

  The banners now write the name out (the V2 parser can't read manifest.name
  there), and the copies said WrightonLabCSU/dram after the rename to
  BortonWrightonLabs/dram. tests/python/test_pipeline_name.py fails if any
  <org>/dram in nextflow.config differs from manifest.name.

  Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>

  ---------


- Filter FeGenie hits by its bitscore cutoffs ([#577](https://github.com/BortonWrightonLabs/DRAM/pull/577)) ([75aa525](https://github.com/BortonWrightonLabs/DRAM/commit/75aa525a61d596fe6eacc887e54f2057f0706705))

  The FeGenie search passed the placeholder info sheet, so
  params.fegenie_list was never read and FeGenie hits were kept on
  e-value (1e-5) alone. Pass the cutoff sheet, as the other HMM databases
  with cutoffs do; hits now have to pass both the e-value and the model's
  bitscore cutoff.

  hmm_parser needs a tab-separated sheet with a `threshold` column. The
  upstream HMM-bitcutoffs.txt has `soft_bitscore_cutoff` and some
  space-separated rows, so the copy on Globus has to be in the
  dram_db_scores.tsv layout (hmm_name, threshold, score_type).

  Tests: the PR config gets a mini cutoff sheet (rows for the mini
  database's models, written by build_mini_dbs.py). Snapshot change: on
  OWC_0001_k121_21365628_5 the FbpC hit (140.2 bits, cutoff 300) is now
  filtered, so the gene's top FeGenie hit is YfeB (71.6 bits, cutoff
  50.9). The CANT-HYD line in the combined annotations changes only
  because that row carries the gene's fegenie_ids.



### Documentation

- Stop copying parameter defaults and resource values into usage.md ([#570](https://github.com/BortonWrightonLabs/DRAM/pull/570)) ([7619d41](https://github.com/BortonWrightonLabs/DRAM/commit/7619d41beee30bd0dc37acc524d845890ed277af))

  Readthedocs builds the parameter page from nextflow_schema.json on every
  build, and conf/base.config holds the resource requests. The copies in
  usage.md (search resource table, generic label table, --max_* values,
  input patterns, opt-in defaults, sheet defaults) drift whenever those
  change. Point to the source instead, and say so in contributing.md.



### Performance

- Stream HMM profiles into hmmsearch instead of loading them all ([#559](https://github.com/BortonWrightonLabs/DRAM/pull/559)) ([4dfa315](https://github.com/BortonWrightonLabs/DRAM/commit/4dfa315cfd6874470ba90307ed0015c50e503e32))

  KOfam peak memory 4.4 -> 1.4 GB on one genome, identical domtblout.
  Also drops a debug print of every loaded HMM.


- Run dbCAN on its job's CPUs instead of every core on the node ([#561](https://github.com/BortonWrightonLabs/DRAM/pull/561)) ([c4305c3](https://github.com/BortonWrightonLabs/DRAM/commit/c4305c3c32a098ff6b899a39d079b909d49c2ce5))

  run_dbcan's --threads defaults to all of the machine's cores, and the
  nf-core rundbcan modules don't pass task.cpus. So each dbCAN task (6 CPUs
  by default) ran ~10 threads on a 24-core laptop, and up to 96 on a cluster
  node, using cores reserved by other jobs. Pass --threads ${task.cpus}
  through ext.args, which both modules already forward.

  Measured on two genomes: CPU per task -30% (~1,200 -> ~830 s), cores busy
  ~10 -> ~4.2, identical dbCAN outputs and raw-annotations.tsv. Each task
  takes longer alone (~2 -> ~3.2 min) because it no longer borrows cores.


- Request one CPU for gene calling, and a time limit that grows per genome ([#567](https://github.com/BortonWrightonLabs/DRAM/pull/567)) ([554194e](https://github.com/BortonWrightonLabs/DRAM/commit/554194e94ef4f0174d13e73aa79e6d76971c6432))

  * perf: request one CPU for gene calling, and a time limit that grows per genome

  Prodigal has no threads option. On the lab cluster's Nov 2026 benchmarks,
  19,334 small-genome CALL_GENES tasks used 1.01 CPUs and 46 MB median (max
  1.11 CPUs, 197 MB) against a request of 4 CPUs and 12 GB, and took 7-22 s
  median (max 5 min) against a 4 h limit per genome in the batch.

  CALL_GENES now requests 1 CPU in every class, 4 GB for small genomes (room
  for reformat.sh's JVM), and 1 h + a per-genome rate x call_batch_size, so a
  batch of 25 small genomes asks for 7 h 15 min instead of 100 h. Medium and
  large memory and rates are unmeasured and unchanged.

  * docs: point to conf/base.config for per-class requests instead of copying them

  The usage table repeated each label's requests, and the class sizes repeated
  the schema's defaults; both drift when the config changes. The parameter page
  built from nextflow_schema.json already shows the defaults.

  * feat: batch gene calling, RNA scans and searches 10 inputs per task by default ([#568](https://github.com/BortonWrightonLabs/DRAM/pull/568))

  `call_batch_size`, `rna_batch_size` and `search_batch_size` now default to
  10 instead of 1. On the lab cluster's Nov 2026 benchmarks, 81% of tasks did
  under a minute of work and paid 5-40 s each in scheduling and start-up; a
  model of the 2,506-genome runs puts batch 10 within a few percent of batch 25,
  while larger batches only cost parallelism on small runs. Set a size to 1 to
  stream each input as before.

  `call_batch_max_size` and `rna_batch_max_size` now default to null, which
  follows `--resource_class_small_max_size`, so only small inputs are batched:
  the medium and large per-input time rates are unmeasured.

  RNA scan time is now 1 h + a per-input rate x `rna_batch_size`, as for gene
  calling, instead of 4 h x the batch size, which would ask for 40 h at 10. The
  small rate (30 min per input) is unmeasured.



### Miscellaneous Tasks

- Keep nf-test out of local scratch copies of the pipeline ([#569](https://github.com/BortonWrightonLabs/DRAM/pull/569)) ([68a6173](https://github.com/BortonWrightonLabs/DRAM/commit/68a617365c87159eb8a37176e55c6091bdce4a1b))

  nf-test searches the whole checkout (testsDir "."), so a copy of DRAM under
  the gitignored scratch/ had its tests run against this checkout's config,
  failing whenever the two disagreed. CI has no scratch/, so only local runs
  were affected.


- Bump dram-rules for Summarize Gene Abundance and RGI rules ([#578](https://github.com/BortonWrightonLabs/DRAM/pull/578)) ([94246a4](https://github.com/BortonWrightonLabs/DRAM/commit/94246a4c35ec9a4ae0e1d50bbc3301619af56435))

  * chore: bump dram-rules for Summarize Gene Abundance and RGI rules

  bin/rules 1ba7c40 -> 766f62b:
  - Summarize reports Gene Abundance per sample with --mapping, ecosystem
    summaries included (dram-rules #82).
  - CARD hits match antibiotic resistance rules by their ARO numbers, and
    RGI's "; "-joined gene families, drug classes and mechanisms are split
    before matching (dram-rules #83).
  - Common and traits rule updates: the 3-hydroxypropionate bi-cycle joins
    CO2 fixation, antibiotic gene descriptions, EC descriptions.

  Snapshots: the mapping tests' summaries gain mean_abundance_<sample>
  columns; summary and ecosystem sheet row counts and contents follow the
  rule updates.

  * docs: describe --use_rgi and show it in --help

  RGI's results are merged into the annotations as rgi_* columns, and the
  engineered-systems and gut ecosystem rules read them, so it is no longer
  raw output only or experimental.



## 2.0.0-beta45 - 2026-11-20

[87c1722](https://github.com/BortonWrightonLabs/DRAM/commit/87c17222c47545baf4cdc94d607c5e415776a473)...[cb3a926](https://github.com/BortonWrightonLabs/DRAM/commit/cb3a92689e494087ea89aac619e1ddb1452051e6)

### Highlights

- Fix bug where summary topic output excel book was being tabbed by the `topic_ecosystem`
  column instead of by which sheet things came from.

### Rules

- Bump bin/rules to one worksheet per Summarize Sheet ([#556](https://github.com/BortonWrightonLabs/DRAM/pull/556)) ([cb3a926](https://github.com/BortonWrightonLabs/DRAM/commit/cb3a92689e494087ea89aac619e1ddb1452051e6))

  Move bin/rules 93905d6 -> 1ba7c40. The snapshots were last recorded at
  5254a0c (the earlier bump to 93905d6 didn't re-record them), so this
  re-records the differences from 5254a0c..1ba7c40:

  - 93905d6 (rules data): the gut antibiotic labels are renamed
    (Sulfoamide -> Sulfonamide target-replacement, Aminoglycosde ->
    Aminoglycoside efflux, Multidrug -> Multi drug efflux) and their rules
    look up more Gene IDs. The derived ecosystem summaries gain rows (gut
    865 -> 1011, eng_sys 1035 -> 1065). Every changed label is absent in
    the OWC genomes.
  - 1ba7c40 (outputs): each Summary Collection workbook has one worksheet
    per Summarize Sheet (topic_summary.xlsx: assim, cell, energy, env)
    instead of one per Group. Group stays a topic_ecosystem column. The
    TSVs have a new `sheet` column, which replaces topic_ecosystem in the
    derived ones, and the columns are reordered. The topic worksheets hold
    the same 6819 rows as the old Group worksheets.
  - f324105 (rules data): descriptions and whitespace only.

  No Gene Count, Presence or Coverage changed: the DRAM1 and synthetic
  value baselines pass unchanged, and there are no allowlist edits.
  refine_values.py treats `sheet` as metadata, not a Genome.

  BREAKING CHANGE: Summary workbooks name their worksheets after the
  --topics/--ecos name or custom file stem instead of the Group, and the
  derived Summary TSVs replace topic_ecosystem with `sheet`. With
  --summarize, --sum_custom and --viz_custom file names must be valid
  Excel worksheet names.



## 2.0.0-beta44 - 2026-11-19

[92d6183](https://github.com/BortonWrightonLabs/DRAM/commit/92d61833e1ffe1505db9f4884079febc6c67caed)...[caeebbb](https://github.com/BortonWrightonLabs/DRAM/commit/caeebbb60fb9c2e606c7582c2ae6bcc21376c509)

### Highlights

- With --mapping and --annotate, raw-annotations.tsv now has a sample:<name> abundance column per sample.
- --ecos and --topics accept `all`.
- --rename no longer double-prefixes FASTAs whose headers already start with the file name.
- New antibiotic rules in the common and gut rules.

### Features

- COMBINE_ANNOTATIONS attaches the mapping file as Sample Columns ([#555](https://github.com/BortonWrightonLabs/DRAM/pull/555)) ([c329547](https://github.com/BortonWrightonLabs/DRAM/commit/c3295477e124832f96a25e98cccbe0751c4a29c0))

  * feat: bump bin/rules: `all` for --ecos and --topics, Sample Columns in annotations

  dram-rules 5254a0c. Annotations with sample:<name> columns stand in for a
  mapping file in Refine; COMBINE_ANNOTATIONS attaches them next.

  * feat: COMBINE_ANNOTATIONS attaches the mapping file as Sample Columns

  With --mapping and --annotate, raw-annotations.tsv gets one sample:<name>
  column per Sample, after every other column, joined by gene or genome as
  dram-rules' join_mapping decides. REFINE then reads the abundances from the
  annotations; with --annotations it still gets --mapping. order_columns keeps
  Sample Columns last at every later step.

  * docs: the mapping file becomes Sample Columns in raw-annotations.tsv

  Also compare the mapping nf-test's abundances as numbers: nft-csv parses them.

  * test: review fixes for the mapping tests

  - tests/mapping.nf.test snapshots every published table but ANNOTATE's, so a new Refine output folder fails the snapshot instead of being skipped
  - a pytest checks utils/columns.py, and the dram_rules.definitions it imports, load with only the standard library
  - combine_owc is reused by test_owc_hits_join_called_genes; read_owc is renamed read_tsv
  - docs/contributing.md lists the gene mapping fixture


- --rename leaves FASTAs whose headers already carry the file name unchanged ([#553](https://github.com/BortonWrightonLabs/DRAM/pull/553)) ([2bef678](https://github.com/BortonWrightonLabs/DRAM/commit/2bef678a59c8029817e0f7dfca51e112dbb7c188))

  Every rename (assembly FASTAs, input proteins and input gene nucleotides)
  now runs one RENAME process and one rename_headers.py call per batch,
  replacing bbmap rename.sh. A file whose headers all start with
  <name>_ is symlinked through instead of being prefixed twice; a file
  where only some do is renamed in full with a warning.

  Renamed assembly FASTAs keep their input extension and line wrapping
  instead of becoming .fa wrapped at 70 columns; the OWC snapshot's
  RENAMED_HEADERS checksums change accordingly.



### Rules

- Update common and gut rules with new antiobiotic rules ([caeebbb](https://github.com/BortonWrightonLabs/DRAM/commit/caeebbb60fb9c2e606c7582c2ae6bcc21376c509))



### Build

- COMBINE_ANNOTATIONS runs on REFINE's environment ([#554](https://github.com/BortonWrightonLabs/DRAM/pull/554)) ([cbfb4c0](https://github.com/BortonWrightonLabs/DRAM/commit/cbfb4c007cfa2bfe6a0476657159cb5b571afa52))

  * build: annotate container on polars 2

  COMBINE_ANNOTATIONS will import dram-rules, which needs polars >=2,<3. The
  annotate environment gets the same bound and its images are rebuilt with
  wave (polars 1.42.1 -> 2.1.0, pandas 3.0.3 -> 3.1.1); every module on that
  image points at the new tags. A pytest fails when the environment's bound
  and bin/rules/pyproject.toml's differ.

  * build: COMBINE_ANNOTATIONS runs on REFINE's environment

  dram-rules needs pandas <3 as well as polars 2, and the annotate image ships
  pandas 3, so instead of moving the annotate environment to polars 2,
  COMBINE_ANNOTATIONS uses REFINE's environment, the one that copies
  dram-rules' dependencies. That environment gets scikit-bio (FASTA reading)
  and dram-rules' bounds for pyarrow, lark and xlsxwriter, and drops networkx,
  which nothing on the image imports. The annotate environment drops polars:
  combine_annotations.py was its only user. Both images are rebuilt.

  test_refine_env.py replaces the polars-only check: every dependency in
  bin/rules/pyproject.toml must be in REFINE's environment with the same
  bound, and its Python must fit requires-python.



### Miscellaneous Tasks

- Changelog sections in parser order, internal fixes apart, unreleased fixes left out ([#551](https://github.com/BortonWrightonLabs/DRAM/pull/551)) ([ff95346](https://github.com/BortonWrightonLabs/DRAM/commit/ff95346634354e51953e197e11b08ae5f1bb793b))

  cliff.toml (needs git-cliff 2.14.1+ for commit_groups):
  - Sections follow commit_parsers order (commit_groups) instead of A-Z, so
    Features and Bug Fixes come first.
  - `style:` commits are skipped; git-cliff also skips commits listed in
    .git-blame-ignore-revs.
  - `fix(internal):` (any type scoped internal) goes under an Internal
    subheading of its section.
  - A commit with a `Fixes: <sha>` trailer naming a commit in the same
    release is left out: users never saw that bug.

  docs/contributing.md: the commit conventions above, in Contribution
  workflow.


- Skip the test suite when a PR only changes docs or other non-code files ([#552](https://github.com/BortonWrightonLabs/DRAM/pull/552)) ([9d51709](https://github.com/BortonWrightonLabs/DRAM/commit/9d51709691eed9c38820de15616210640e893b1b))

  * ci: skip the test suite when a PR only changes docs or other non-code files

  The PR gate (pixi run test, docker + apptainer) moves from ci.yaml to
  tests.yml, with paths-ignore for markdown, docs/, LICENSE, cliff.toml and
  editor/lint/docs-hosting config. Pre-commit stays in ci.yaml and runs on
  every PR and push.

  - kofam-cache moves with it, so KOFAM_RELEASE (the cache key) is defined
    once; pushes to dev that only change those paths don't rebuild it.
  - The ignore list is an exclude list: a non-code path missing from it only
    runs the tests, it never skips them for code.
  - Neither job is a required check (dev has no branch protection). A
    workflow skipped by paths-ignore leaves its checks pending, so the
    comment in tests.yml says to switch to a job-level filter if `test`
    becomes required.
  - docs/contributing.md says which PRs skip the test gate.

  * ci: rename ci.yaml to pre-commit.yml

  It only runs pre-commit now; the tests are in tests.yml. The workflow is
  named Pre-commit and its job pre-commit, so the check reads
  `Pre-commit / pre-commit` (nothing requires the old `CI on push / ci`).
  tests.yml also ignores changes to pre-commit.yml, and
  tests/data/db/README.md points at tests.yml for KOFAM_RELEASE.


- Update ci and git cliff to allow rules type ([2ec4b77](https://github.com/BortonWrightonLabs/DRAM/commit/2ec4b77069f3b2c23cc6cd7ce381a13fbb333b99))



## 2.0.0-beta43 - 2026-11-18

[5042b5c](https://github.com/BortonWrightonLabs/DRAM/commit/5042b5c3cd26c9a7623197470f49f5ac43c4fd6f)...[b348c8d](https://github.com/BortonWrightonLabs/DRAM/commit/b348c8d01d5d79c79b15142c45644aa6920e7dd2)

### Highlights

#### One Refine step for Summarize, Visualize and Traits

- DRAM's distill.py and dram_viz.py are replaced by the single dram-rules command (the bin/rules submodule), run as one REFINE process. --summarize, --visualize and --traits still each work on their own, and the new --refine runs all three.
- Params now match dram-rules: --ecos (shared by visualize and summarize), --topics, --sum_custom, --viz_custom, --traits_custom, --mapping, --common_rules_tsv. The old sum_*, viz_*, trait_*, distill_*, --product and --adjectives params still work for now but print a deprecation warning.
- New output layout: SUMMARIZE/{topic,ecosystem,custom}_summary.{xlsx,tsv}, VISUALIZE/<sheet>/, TRAITS/. summarized_genomes.tsv is gone.
- Custom viz/traits sheets are now added next to the built-in ones instead of replacing them.

#### Ecosystem summaries now come from the viz ecosystem rules (BREAKING)

- The hand-kept distill_<eco> sheets had drifted from the viz ecosystem rules, so they are deleted. The ecosystem summary is now built every run from the viz ecosystem sheets: one row per gene ID their rules look up, with the rules and groups that use it. Update a viz rule and the summary follows.
- ecosystem_summary's label column is now gene_id, rule and group are new columns, and pathway, header and subheader are gone. Bare CAZy families are counted only as Family;EC gene IDs there.
- The marine sheet is now aquatic.
- New --descriptions param: give your own gene_id/description tables for the ecosystem summary and for the summary made from your --viz_custom sheets (custom_derived_summary).

#### Custom rule functions and a new rule language

- You can now write your own rule functions in Python (decorate them with @rule_function) and load them with dram-rules --functions my_functions.py. Docs: bin/rules/docs/custom_rule_functions.md. This works in standalone dram-rules; DRAM doesn't pass --functions through to dram-rules yet.
- New rule syntax: keyword arguments and comparison operators (>=, >, <=, <, ==, !=), and at_least(n, group, mode=PRESENCE|COUNTS) with the mode optional. not() now works on row filters and per-sample values.
- Renamed and removed functions. If your custom sheets use these, they need updating, and the error message tells you what to write instead:
  - column_count_values -> filter_compare(...) -> count_rows(...)
  - column_sum_values -> sum_column
  - path_steps/path_subunits -> rule_options {"coverage": ...}
- filter_contains and tax now match plain text unless you pass regex=true.
- New rule docs: bin/rules/docs/rules_parser.md, rule_functions.md, custom_rule_functions.md

#### Rule and output bug fixes

- Rules on pfam and cazy hits never matched before. They do now.
- at_least(n, COUNTS, ...) was acting like PRESENCE. It counts hits now, which fixes Cyc2 (e.g. A. ferrooxidans now scores Iron Oxidation = true).
- Traits now honor rule_options include_when. probable-iron-reduction is skipped when there's no KEGG, instead of failing the run.
- --mapping fixes: mixed-case gene IDs (e.g. McrA) were getting 0 abundance, decimal abundances could turn into 0, and rules that read annotation rows (count_rows, tax(), ...) crashed. Wide-table row counts also changed from run to run; now they don't.
- Viz taxonomy: genomes with a partial or missing lineage, or a lineage that is a prefix of another genome's, now show up. The Taxonomy Label select relabels the y-axis by rank.
- Summarize counts each tRNA once. Identical tRNAs on one scaffold used to be multiplied (e.g. 7 Gly (GCC) tRNAs counted as 25).
- New iron rules for traits and new Sox aliases in the common rules. The aquatic hydrogenase rules now use the FeFe_group*/NiFe_group* gene IDs.
- Much faster and lighter dram-rules on big runs with a mapping file (1:20 -> 0:17, 14.5 -> 4.3 GB peak; a by-genome mapping that used to run out of memory at 40.9 GB now uses 4 GB).

#### Annotation output changes

- Annotation columns are now ordered: gene and genome metadata first, then each database A-Z with its <db>_id first. Columns without an underscore are no longer silently dropped.
- HMM descriptions are written as <db>_description (they were a bare "description" that collided across databases).
- PRODIGAL called_genes_table gene_number is now Prodigal's gene number (it held part of gc_cont before, e.g. cont=0.439).

#### Testing

- Overhaul DRAM test suite (pixi run test / test-full) that runs on every PR with docker and apptainer, and checks Summarize/Visualize/Traits values against DRAM1. See docs/contributing.md.
- Docker tasks that fail before starting (exit 125, e.g. a dropped image pull) are retried.

### Features

- Test suite with a PR gate, and annotation columns ordered by database ([66982bb](https://github.com/BortonWrightonLabs/DRAM/commit/66982bb4b30ae738a770e5213af3e47459b99e6b))

  Adds a two-tier test suite (pixi run test / test-full) with a PR-gate CI
  matrix over docker and apptainer, and fixes the pipeline bugs it exposed.

  User-facing changes:
  - Annotation columns are ordered metadata first (gene, then genome), then
    one group per database A-Z with <db>_id first, then any other columns.
    A column's database is the longest prefix with a <db>_id column. One
    shared function (bin/utils/columns.py) is used by every step that
    writes annotation columns. Columns without an underscore are no longer
    silently dropped.
  - ADD_ANNOTATIONS, ADD_BIN_QUALITY, ADD_TAXA and MERGE_ANNOTATIONS run
    bin/ scripts instead of inline Python.
  - fix: HMM hit descriptions are written as <db>_description (were a bare
    `description` that collided across databases).
  - fix: PRODIGAL/*_called_genes_table.tsv gene_number is Prodigal's gene
    number (was part of gc_cont, e.g. cont=0.439).
  - fix: Summarize counts each tRNA once. tRNAs were keyed by scaffold, so
    identical tRNAs on one scaffold counted once and the join back to the
    genome multiplied that by the scaffold's tRNA count (7 Gly (GCC)
    tRNAs counted 25).

  Tests:
  - PR gate: pytest for combine_annotations, hmm_parser, rename_headers,
    generate_gff, parse_faa, the add/merge scripts and the fixture scripts;
    OWC end-to-end on mini databases (tests/data/db) with snapshots of
    published outputs; Summarize/Traits/Visualize on the DRAM1 and
    synthetic fixtures through a value comparator
    (tests/scripts/refine_values.py: Gene Count per label and genome,
    Presence/Coverage per rule, sheet and genome; reads today's and the
    Refine layout) against baselines recorded at bin/rules 1b098eb, plus
    Gene Counts vs DRAM1's metabolism_summary.xlsx.
  - CI checks out the dram-rules submodule and caps PR-gate resources to
    the 4-CPU runner.
  - Fixtures: mini databases (KOfam built in CI from GenomeNet), anonymized
    DRAM1 annotations in DRAM2 format, synthetic annotations for databases
    DRAM1 never ran.
  - Full tier: one real database per search type (kofam, dram_db, tcdb,
    camper, dbcan, rgi); OWC coordinates, strand and per-gene KOfam KOs vs
    DRAM1. Known differences (KOfam vs DRAM1's KEGG, pseudo tRNAs, DRAM1
    counting only the best CAZy hit) are in tests/data/allowlist.tsv.
  - fix: tests/nextflow.config points dbcan_version_file at databases/
    (every full-tier test failed on it under nf-test).

  CI robustness:
  - Docker task exit 125 (`docker run` failed before the task started,
    e.g. a dropped image pull) is retried (conf/base.config, so users get
    it too).
  - All apptainer tests share one NXF_APPTAINER_CACHEDIR, and if the tests
    fail with "Failed to pull singularity image" the nf-tests run once
    more, reusing cached images.
  - The KOfam mini-database is built by .github/actions/kofam-mini-db and
    cached on push to dev, so every PR can restore it.
  - Actions on their Node 24 majors; Dependabot opens one grouped PR a
    week for action updates in .github/.

  Docs: contributing.md asks for things that can't go stale (derive from
  the source of truth or use the tool's feature, not hand-kept lists).


- One Refine process for Summarize, Visualize and Traits ([#548](https://github.com/BortonWrightonLabs/DRAM/pull/548)) ([891253c](https://github.com/BortonWrightonLabs/DRAM/commit/891253c2fe50fc2b898cd90f14d2ddb38c77b277))

  Bumps bin/rules to dram-rules c816c1c, whose single dram-rules command
  replaces dram_viz.py and DRAM's own distill.py, and runs all three
  Refinements in one REFINE process.

  User-facing changes:
  - --summarize, --visualize and --traits still each work; --refine runs
    all three (full_mode uses it).
  - Params mirror dram-rules: --ecos (shared by visualize and summarize),
    --topics, --sum_custom, --viz_custom, --traits_custom, --mapping,
    --common_rules_tsv. sum_*, viz_*, trait_*, distill_*, --product and
    --adjectives still work with a deprecation warning.
  - Outputs: SUMMARIZE/{topic,ecosystem,custom}_summary.{xlsx,tsv},
    VISUALIZE/<sheet>/, TRAITS/. summarized_genomes.tsv is gone.
  - --summarize alone also runs all five ecosystem sheets (dram-rules
    default); custom viz/traits sheets add to the built-in ones instead of
    replacing them; ecos/topics are validated by dram-rules.

  Tests:
  - Value comparator reads the new layout; 15 value changes allowlisted,
    each traced to a dram-rules rule edit (ebae146, 8fdc3c6, 474c660).
  - OWC snapshot re-recorded: only Refine file names changed.
  - Built-in Summarize Sheets used directly (dedup landed upstream).


- Bump bin/rules to derived ecosystem summaries; document testing ([#550](https://github.com/BortonWrightonLabs/DRAM/pull/550)) ([b348c8d](https://github.com/BortonWrightonLabs/DRAM/commit/b348c8d01d5d79c79b15142c45644aa6920e7dd2))

  bin/rules goes from c816c1c to 1a74997: ecosystem summaries are now
  derived each run from the visualize ecosystem sheets (one row per Gene
  ID their rules look up) instead of the hand-kept distill sheets.

  - New --descriptions param, passed to dram-rules: custom Description
    Tables (gene_id, description) for ecosystem_summary and
    custom_derived_summary. A summarize.nf.test case checks a --viz_custom
    sheet's custom_derived_summary uses them, and leaves an undescribed
    Gene ID empty.
  - The value comparator treats the new rule and group columns as
    metadata, and its comment says what the list must match.
  - Baselines re-recorded at 1a74997. Every value difference was an
    ecosystem label appearing or disappearing; no Gene Count changed for
    a label present before and after. The earlier allowlisted c816c1c
    changes fold into the new baselines, so their entries are removed.
  - Bare CAZy families are no longer in any Summarize output, so the
    DRAM1 check compares few CAZy counts; its CAZy allowlist entries are
    removed.
  - OWC snapshot: derived columns, the marine sheet is now aquatic, more
    ecosystem rows, and the K26847 whitespace fix in the energy topic
    sheet.
  - docs/contributing.md gains a Contribution workflow section and a
    Testing section: the pixi tasks, what tests assert, where tests and
    fixtures live, snapshot and value diffs, re-recording a baseline
    versus allowlisting a difference, and bumping bin/rules. The fixture
    READMEs keep only what describes their data, point there, and name
    no bin/rules commit (git records it). README.md links the guide.

  BREAKING CHANGE: SUMMARIZE/ecosystem_summary's label column is now
  gene_id, rule and group are new, and pathway, header and subheader are
  gone. CAZy families are counted only as Family;EC Gene IDs there.



### Miscellaneous Tasks

- Require conventional PR titles; fix git-cliff commit bodies ([#549](https://github.com/BortonWrightonLabs/DRAM/pull/549)) ([235b87b](https://github.com/BortonWrightonLabs/DRAM/commit/235b87b76399b646579a287c67157198e02f338d))

  Squash merges into dev take their title from the PR title, and git-cliff
  groups the changelog by it, so a PR title check now enforces it.

  - .github/workflows/pr-title.yml: amannn/action-semantic-pull-request
    checks the PR title (and the commit title of single-commit PRs)
    against the conventional commit types.
  - cliff.toml: one group per type the check allows (adds Build, Revert);
    Package kept for older commits.
  - cliff.toml: commit bodies were cut at the first paragraph starting
    `Word:` (git-cliff reads it as a trailer, e.g. "Tests:" or
    "BREAKING CHANGE:") and the rest glued on as ", Tests:- ...". The body
    is now the raw message after the title, so blank lines and markdown
    lists survive. Co-authored-by trailers are dropped, and "([#123](https://github.com/BortonWrightonLabs/DRAM/pull/123))" from
    squash merges links to the PR.



### bin/rules (dram-rules)

[1b098eb](https://github.com/BortonWrightonLabs/dram-rules/commit/1b098ebf7f0d6a2065af6961738e9d7cfbfe79cb)...[1a74997](https://github.com/BortonWrightonLabs/dram-rules/commit/1a749973eb281c0bea67cabe64badfdc8814b6f6)

Changes in the rules submodule that the DRAM commits above do not describe.

#### Bug Fixes

- Add missing group values to ag rules ([977b9d8](https://github.com/BortonWrightonLabs/dram-rules/commit/977b9d8db814cd284f7b3208713a21cf85660445))


- Evaluator bugs in not(), at_least COUNTS, missing columns and caching ([474c660](https://github.com/BortonWrightonLabs/dram-rules/commit/474c660443027603b90c7fbbc27c07bed8e11a9e))

  - not() after a filter in a pipe raised TypeError (not_() got an unexpected
    'masks' argument). not() now always negates its own argument; inside a
    pipe a negated filter is ANDed with the filters before it.
  - at_least(n, COUNTS, ...) never counted: eval_cycle cast hit counts to
    bool, so COUNTS behaved like PRESENCE. Counts are kept; path_steps still
    counts steps, not hits. The mode is now case-insensitive. This makes
    Cyc2 (rules_common.tsv) work, e.g. A. ferrooxidans now scores Iron
    Oxidation = true.
  - filter_contains on a missing column was silently ignored, so the pipe
    ran unfiltered. It now raises a RuleError like filter_compare, and the
    message shows the rule_options to skip the rule instead.
  - evaluate_rules (the traits path) now honours rule_options include_when,
    parsed once into CompiledRules.rule_options; it previously ignored it.
    probable-iron-reduction in traits_rules.tsv now requires
    kegg_description, so traits runs without KEGG skip it instead of
    failing. Existing taxonomy include_when options on traits now apply too.
  - tax/column_count_values/column_sum_values crashed with a ShapeError when
    a sample had no annotation rows; that sample is now False.
  - get_val_cols built an AssertionError without raising it.
  - functools.cache on Evaluator methods was shared by the whole class and
    kept every Evaluator (and its annotations) alive; caches are now
    per instance.


- Build taxonomy tree by lineage path ([c373cab](https://github.com/BortonWrightonLabs/dram-rules/commit/c373cab2bf3a08c0da904ebac3b18dd427a8739b))

  Partial lineages (e.g. 'Unclassified Bacteria') no longer recurse forever,
  and empty ranks shared across lineages (f__, g__) no longer merge their
  children into each other's branches.


- Mixed-case gene ids get their abundance with --mapping ([4b5d2d4](https://github.com/BortonWrightonLabs/dram-rules/commit/4b5d2d4c02949cb608a976ebd2bcda269c6b2152))

  The abundance join compared uppercased hits against the rules' original
  spelling, so ids like McrA summed to 0. Also fix --save_dataframes with
  --mapping, which assumed every table had a genome column. Adds an
  end-to-end CLI test.


- Plot genomes without a full taxonomy lineage ([3a52594](https://github.com/BortonWrightonLabs/dram-rules/commit/3a525949e8601679a7001bd4990a05849417977f))

  The taxonomy filter only matched 7-rank lineages, so genomes with a
  partial or missing taxonomy never appeared. Match any leaf of the tree
  and always keep genomes that have no taxonomy.


- Keep decimal abundances in mapping files ([0116573](https://github.com/BortonWrightonLabs/dram-rules/commit/01165730f868e30a6d6d2710ae052148dd508d55))

  Column types were guessed from the first 100 rows, and ignore_errors turned
  later decimals in an integer-looking column into null, then 0. Infer from
  all rows and let malformed files fail loudly.


- Rules that read annotation rows work with --mapping ([6496e39](https://github.com/BortonWrightonLabs/dram-rules/commit/6496e390fab0fe23b1005c4714dbf21645aac320))

  Per-sample evaluation passed the raw annotations, which have no sample
  column, so count_rows, sum_column and tax() crashed. Give it the annotation
  rows of each sample: every gene with a non-zero abundance in that sample.


- Plot genomes whose lineage is a prefix of another's ([6356d05](https://github.com/BortonWrightonLabs/dram-rules/commit/6356d054eef5b46f056d66cbe61323c3c860cf0c))

  The taxonomy filter only matched leaf nodes, so a genome at an inner node
  (d__B;p__C next to d__B;p__C;c__X) never appeared. Node ids are whole
  lineages, so match each genome against every selected node.


- Round abundances in the wide tables' row key ([2f39b37](https://github.com/BortonWrightonLabs/dram-rules/commit/2f39b37e2efafd5f86314510119859fcf09eec4d))

  mean_sample_abundance and sample_abundance are part of the wide tables' row
  key. Means that are equal on paper but were summed in a different order differ
  in their last bits, which split a rule's rows and changed the row count from
  run to run. They are now rounded to 10 significant figures (ABUNDANCE_SIG_FIGS)
  in the wide tables only; the vertical tables keep the full values.

  On the merged drep bins data with its mapping file, three runs now give
  identical wide tables (eng_sys genome: 3,131 rows every run).



#### Documentation

- User docs for rules and rule functions; migration hints ([2231b90](https://github.com/BortonWrightonLabs/dram-rules/commit/2231b905b6180a63d73d7a2b87403c1e08cfb385))

  Add user documentation, written to also replace DRAM2's rules_parser.md:
  - docs/rules_parser.md: rule sheets, the rule language (function calls,
    not(), row filters and pipes), rule_options include_when and
    coverage, changes from earlier syntax, and troubleshooting
  - docs/rule_functions.md: reference for the built-in functions
  - docs/custom_rule_functions.md: writing, loading and testing your own
    rule functions

  Remove the design spec, now superseded by these docs.

  Rules using removed syntax now say what to write instead: path_steps,
  path_subunits, column_count_values and column_sum_values name their
  replacements, and a choice word passed before an optional choice
  parameter (e.g. at_least(2, PRESENCE, [...])) suggests mode=PRESENCE.



#### Features

- Rule function registry, typed rule functions and user functions ([a8e84b9](https://github.com/BortonWrightonLabs/dram-rules/commit/a8e84b946f1662ef79d569ecb14d0052b45063d2))

  Rule functions are now defined once, as plain Python functions decorated
  with @rule_function (dram_rules.rules_api). Type hints on the parameters
  decide how each rule argument is read, and the return hint (PerSample or
  RowFilter) decides where the function can be used. Built-ins live in
  rule_parser/functions.py and use the same API, and users can add their
  own with --functions FILE (repeatable). See docs/rule-functions-spec.md.

  Compiling rules (RuleCompiler) matches each call to its function,
  converts its arguments, and checks placement when the sheets load: row
  filters only before `->`, per-sample values everywhere else. Gene IDs
  are collected from sub-rule arguments automatically. Errors name the
  rule, quote aliases as written, and give the chain of aliases an error
  is in. While evaluating, every function result is checked against its
  return hint, with a message saying what was returned and how to fix it.
  User functions get read-only views of shared arrays.

  Language changes (bundled sheets migrated, outputs unchanged):
  - keyword arguments and comparison operators (>=, >, <=, <, ==, !=)
  - at_least(n, group, mode=PRESENCE|COUNTS), mode optional
  - column_count_values -> filter_compare(...) -> count_rows(...);
    column_sum_values -> sum_column
  - filter_contains and tax match plain text unless regex=true; tax now
    honours pipe filters
  - not() is part of the language, like & and |, and works on row filters
    and per-sample values
  - path_steps/path_subunits replaced by rule_options {"coverage": ...};
    mixed coverage settings in one heatmap group are an error at load time
  - probable-iron-reduction also requires heme_regulatory_motif_count

  Also removes the unused step-order graph (trees_by_rules) and the
  networkx dependency.


- Taxonomy Label select relabels the y-axis by rank ([7449617](https://github.com/BortonWrightonLabs/dram-rules/commit/7449617dfd5dcad3ea229d1c775f4c660ad0a15c))

  With 'Show Taxonomy on Y Axis' ticked, the first genome chart is labelled
  '<rank> | <genome>' for the chosen rank (genome alone when the lineage has
  no such rank). Previously the select was ignored and genomes sharing a
  lineage collapsed onto one full-lineage row.



#### Performance

- Speed up present-map building and rule loading; fix pfam/cazy parsing ([09acbf4](https://github.com/BortonWrightonLabs/dram-rules/commit/09acbf41059355e1f846fb3e983e284538debd24))

  prepare_present_map_df processed every annotation column in sequence on
  the full frame (cast, explode, uppercase), then unpivoted ~47M rows before
  the join discarded almost all of them. Each column is now its own lazy
  branch, concatenated and collected once. ~6.5s -> ~0.6s on the 63-genome
  test file, cutting the bgc run from ~10.7s to ~4.9s wall. Output is
  identical for all bundled rule systems.

  load_rules now collects once and parses each unique rule string once
  (previously the whole plan, Lark parse included, ran four times), and the
  parser is cached per process. Rule strings stay as a String column rather
  than pl.Object.

  Column parsers are now a readable table (ID_PARSERS, renamed from
  ID_EXPR_DICT) of named parsers, with SUFFIX_PARSERS and DEFAULT_PARSER as
  fallbacks so unknown database columns are still searched. Uppercasing and
  "EC:" handling happen once in _match_key.

  Fixes:
  - pfam_hits/pfam_id and cazy_hits never matched rules: str.extract_all
    returns the whole match, ignoring capture groups.
  - from_rules mutated the shared BACKUP_GROUPBY_COLUMNS default, so later
    calls in the same process lost topic_ecosystem as a backup group column.


- Read mapping files fast and keep annotations lazy ([549a10c](https://github.com/BortonWrightonLabs/dram-rules/commit/549a10c707358ef7afb3c2c043e7ae295f820a0d))

  - Read mapping sample columns as Float64 with types inferred from the
    first 10k rows instead of the whole file (58 s of a 77 s run).
  - Keep only non-zero sample abundances; join by-genome mappings on
    genome instead of copying abundances onto every gene.
  - Scan annotations lazily; Rows.df collects them on first use, so runs
    whose rules never read rows never load them.
  - Move mapping loading into processing.load_mapping; add scan_tsv.

  Big annotations + mapping: 1:20 -> 0:17, peak RSS 14.5 -> 4.3 GB.
  By-genome mapping: OOM-killed at 40.9 GB -> 0:14, 4.0 GB.


- Sheets whose rules read rows share one in-memory copy of the annotations ([825b315](https://github.com/BortonWrightonLabs/dram-rules/commit/825b3159a2e431df8fd6c1de2fe812a0a252a906))

  Before, each sheet whose rules read annotation rows (tax(), count_rows,
  filters, also through aliases) read the whole annotations file again. Now the
  CLI collects the annotations once, after building the Hits, and only when some
  sheet's rule reads rows (CompiledRules.reads_rows). Visualize, traits, the
  sample level and summarize all use that copy.

  The per-sample join with a mapping file is still rebuilt for each sheet, from
  memory: it has a row per gene per sample, so holding it for the whole run could
  cost more memory than rebuilding it.

  On raw-anno-63-plus-with-taxa.tsv:
  - --viz --ecos ag,bgc,eng_sys,gut --traits: 32.4 s, 6.3 GB -> 30.4 s, 3.5 GB peak
  - --viz --ecos gut --traits --sum (7 sheets): 104-106 s, 4.0-5.1 GB -> 100.5-101 s, 3.5 GB
  - --viz --ecos ag (no rule reads rows): unchanged, 5.8 s, 2.4 GB
  All output tables are identical.

  Also adds a test for get_val_cols' multiple-value-column error; the inserted
  lines put it in the diff, so the coverage gate now checks it.



#### Rules

- Update common rules with new iron rules for traits ([ebae146](https://github.com/BortonWrightonLabs/dram-rules/commit/ebae146a3cd89e9c4565cb0ac548537b606f921c))


- Update common rules with new iron rules for traits ([cf5a84a](https://github.com/BortonWrightonLabs/dram-rules/commit/cf5a84a8309fd4af10ca1623792a20464976d5a5))


- Add SoxXA, SoxYZ and SoxB aliases to the common rules ([d4dfcc2](https://github.com/BortonWrightonLabs/dram-rules/commit/d4dfcc2ea8a31bbe4beae75bcd8ba07741dbf608))

  The aquatic sheet's Sulfur-Oxidation-Sox rule uses them; without them
  --ecos aquatic stopped on an undefined alias.


<!-- generated by git-cliff -->


## 2.0.0-beta42 - 2026-11-09

[ebe8f31](https://github.com/BortonWrightonLabs/DRAM/commit/ebe8f31505be6bf6937923e6dc5a7670451681fe)...[9070261](https://github.com/BortonWrightonLabs/DRAM/commit/9070261c37c6ceab75d976acb29382e197e3b3da)

### Bug Fixes

- Traits bash glob problem fix with mv ([f9b04e6](https://github.com/BortonWrightonLabs/DRAM/commit/f9b04e69226e20e7dd73813f020e4d884c610ed4))



### Documentation

- Update install and usage instructions ([675d03f](https://github.com/BortonWrightonLabs/DRAM/commit/675d03f700fd59e927b031b41ac33e8230e41672))



### Features

- Parse RGI output ([b9e85ed](https://github.com/BortonWrightonLabs/DRAM/commit/b9e85edd2a10d3dd825918eb15dae7d616944763))

  -Parse RGI output to raw annotations file
  -Update rules submodule to newest version
    -Add RGI annotations parsing to rules so rules can use RGI
    -Also newest version includes heatmap hover showing which gene_ids are present for for each rule


- Update rules to include new features and fixes ([9070261](https://github.com/BortonWrightonLabs/DRAM/commit/9070261c37c6ceab75d976acb29382e197e3b3da))
- fix:Match EC nums with/without EC: prefix
- fix:Raise error if no group or backup group defined on row
  If no group entry or backup group entry defined, raise error instead of silently eating the row
- feat:allow use of brack or parenthesis for grouping
- fix:check what group col is before filling in backup group columns
- feat(viz): show rule name in heatmap
- fix:backup group check fix part 2, electric boogaloo



## 2.0.0-beta41 - 2026-11-08

[ebe8f31](https://github.com/BortonWrightonLabs/DRAM/commit/ebe8f31505be6bf6937923e6dc5a7670451681fe)...[b9e85ed](https://github.com/BortonWrightonLabs/DRAM/commit/b9e85edd2a10d3dd825918eb15dae7d616944763)

### Documentation

- Update install and usage instructions ([675d03f](https://github.com/BortonWrightonLabs/DRAM/commit/675d03f700fd59e927b031b41ac33e8230e41672))



### Features

- Parse RGI output ([b9e85ed](https://github.com/BortonWrightonLabs/DRAM/commit/b9e85edd2a10d3dd825918eb15dae7d616944763))

  -Parse RGI output to raw annotations file
  -Update rules submodule to newest version
    -Add RGI annotations parsing to rules so rules can use RGI
    -Also newest version includes heatmap hover showing which gene_ids are present for for each rule



## 2.0.0-beta40 - 2026-10-27

[c9018fc](https://github.com/BortonWrightonLabs/DRAM/commit/c9018fc6fc57e5fb6f317370d4fb43e1a98e3d82)...[a962b41](https://github.com/BortonWrightonLabs/DRAM/commit/a962b4120c94d8279991086725362f1444f3b09d)

### Bug Fixes

- Bugfixes with rules submodule ([a962b41](https://github.com/BortonWrightonLabs/DRAM/commit/a962b4120c94d8279991086725362f1444f3b09d))



### Features

- Enrich protein database headers with KO and EC annotations from KFF files ([7ecf8b8](https://github.com/BortonWrightonLabs/DRAM/commit/7ecf8b8a3e41d707529b3e2d4e7753755653f47a))


- Pull accession from HMM if possible ([b7801e2](https://github.com/BortonWrightonLabs/DRAM/commit/b7801e211ab8b8afd8064c719cd2467cd0effb11))



### Package

- Update ag bgc rules for viz, move to wide viz/traits output ([a1f8e19](https://github.com/BortonWrightonLabs/DRAM/commit/a1f8e1908b749915b63f83b785ab46051b94a121))


- Move to using dram_viz/dram-rules as submodule directly ([3b67e62](https://github.com/BortonWrightonLabs/DRAM/commit/3b67e6206a0a42788dfcf0e6997359a6edc5b5e0))

  dram_viz was installed as a conda package before
  Now use it directly as a submodule, so we can iterate
  it faster and easier, but still allow the package to be
  installed as a conda package for desktop use by users.


- Resource class change, and retries ([94dfe80](https://github.com/BortonWrightonLabs/DRAM/commit/94dfe801494e7f34cad2d13b2b3486802da7e460))

  Change resource class size defaults to be much smaller,
  plus make them easier for users to change them in the config
  so that small medium and large can easily by controller.

  Make processes retry by default instead of just finish and crash
  on fail



### Refactor

- Remove desc db in favor of direct mmseqs theader use ([7f96f98](https://github.com/BortonWrightonLabs/DRAM/commit/7f96f98c78959d6cfb170906b440c6c5c2f42d79))

  mmseqs covertalis can return the target header as the descriptions
  instead of relying on the sqlite description database. This is more
  foolproof since any database update can directly pull from the new
  headers. When we build the new kegg database, we can build it with
  updated headers from the kff files.



## 2.0.0-beta39 - 2026-10-08

[4594735](https://github.com/BortonWrightonLabs/DRAM/commit/45947355343e5e9261fd23c59e68c03434a49ece)...[bdcac80](https://github.com/BortonWrightonLabs/DRAM/commit/bdcac8056da8a0080d371a2366e6c8839ed5a1a0)

### Bug Fixes

- Decouple SUMMARIZE from ANNOTATE output through QC for annotations ([bc823d6](https://github.com/BortonWrightonLabs/DRAM/commit/bc823d6b35402dbad41a87d968ad2cbf753ad85b))

  SUMMARIZE was reliant on ANNOTATIONS output directly, through the access
  of ANNOTATE.out.ch_trna_combined (from QC), meaning --annotations
  failed. Now these are decoupled, but QC still outputs to the ANNOTATE
  output namespace.


- No longer gen gff file, fixing dbcan output ([afd40b1](https://github.com/BortonWrightonLabs/DRAM/commit/afd40b1971bc38c5fc135126a2b4d22948c16a97))

  DRAM no longer will try to generate a gff file from called genes. dbcan
  CGC needs a gff file, so called genes can't run CGC anymore, but by
  default we don't need CGC. Add option to save CGC output if users
  want it, but only run CAZyme Annotation normally, and fall back to
  CAZyme Annotation if users input called genes and try to save CGC.

  antiSMASH can also not be ran with called genes anymore because it
  also needs a gff file.



### Documentation

- Update rule parser docs ([bdcac80](https://github.com/BortonWrightonLabs/DRAM/commit/bdcac8056da8a0080d371a2366e6c8839ed5a1a0))



### Features

- Update common rules for traits, ag, and bgc. alias rules syntax ([59af0df](https://github.com/BortonWrightonLabs/DRAM/commit/59af0df029f749f7fb57ce1abb4f84f5537d7ef5))

  Add alias syntax for rules parsing. Must use `@` now for alias.
  Update traits, viz ag, and viz bgc with common rules.
  traits now uses dram_viz directly and outputs df and heatmap


- Update traits, rule_parser, and marine->aquatic ([52bb33c](https://github.com/BortonWrightonLabs/DRAM/commit/52bb33c39525f9b8db4b963ba0b0e82de5745507))



## 2.0.0-beta38 - 2026-10-03

[4594735](https://github.com/BortonWrightonLabs/DRAM/commit/45947355343e5e9261fd23c59e68c03434a49ece)...[59af0df](https://github.com/BortonWrightonLabs/DRAM/commit/59af0df029f749f7fb57ce1abb4f84f5537d7ef5)

### Bug Fixes

- Decouple SUMMARIZE from ANNOTATE output through QC for annotations ([bc823d6](https://github.com/BortonWrightonLabs/DRAM/commit/bc823d6b35402dbad41a87d968ad2cbf753ad85b))

  SUMMARIZE was reliant on ANNOTATIONS output directly, through the access
  of ANNOTATE.out.ch_trna_combined (from QC), meaning --annotations
  failed. Now these are decoupled, but QC still outputs to the ANNOTATE
  output namespace.


- No longer gen gff file, fixing dbcan output ([afd40b1](https://github.com/BortonWrightonLabs/DRAM/commit/afd40b1971bc38c5fc135126a2b4d22948c16a97))

  DRAM no longer will try to generate a gff file from called genes. dbcan
  CGC needs a gff file, so called genes can't run CGC anymore, but by
  default we don't need CGC. Add option to save CGC output if users
  want it, but only run CAZyme Annotation normally, and fall back to
  CAZyme Annotation if users input called genes and try to save CGC.

  antiSMASH can also not be ran with called genes anymore because it
  also needs a gff file.



### Features

- Update common rules for traits, ag, and bgc. alias rules syntax ([59af0df](https://github.com/BortonWrightonLabs/DRAM/commit/59af0df029f749f7fb57ce1abb4f84f5537d7ef5))

  Add alias syntax for rules parsing. Must use `@` now for alias.
  Update traits, viz ag, and viz bgc with common rules.
  traits now uses dram_viz directly and outputs df and heatmap

  Add a syntax to specify aliases, an alias is now preceeded with an @ in the rule definition to resolve the alias, ex: @SomeAlias1 | @SomeAlias2 If you don't preface them with an @ they don't resolve. Need to add a check for if you don't include an @. This would look like checking if any NAME/gene_id defined matches an alias. If you use an alias and it isn't defined, then you get a rules error.

  Add rule_options column option for general rule behavior like requiring certain columns in the annotation for a rule to show up at all.


## 2.0.0-beta37 - 2026-09-08

[24582dc](https://github.com/BortonWrightonLabs/DRAM/commit/24582dc53c47024fd654dab5d5933611153ed51d)...[961ddde](https://github.com/BortonWrightonLabs/DRAM/commit/961ddde2fc8f112ea01ea75c408767c2d777af78)

### Bug Fixes

- Hotfix distill_bgc spacing error ([b7d9ddc](https://github.com/BortonWrightonLabs/DRAM/commit/b7d9ddcd420f6882edd0d1d5cec2a3e14de8b186))


- Email flag fix to send emails on run complete ([5024106](https://github.com/BortonWrightonLabs/DRAM/commit/5024106dd8121125a4ea7a8255786c6ae15ef966))

  The email flag was silently failing for a few reasons. Inocrrect paths to assets,
  not passing the header, and not giving feedback on sendmail result.
  The plaintext email also failed because of not sending the header properly.
  Now it tries sendmail for the html email, if that fails, it uses the plaintext email
  as a backup and lets you know this in the console output and in log.



### Documentation

- Update headers and links ([229ada3](https://github.com/BortonWrightonLabs/DRAM/commit/229ada3668abbdaf0d7508b72dbf003dbd4ce3ad))



### Features

- GPU mmseqs support ([2517f88](https://github.com/BortonWrightonLabs/DRAM/commit/2517f8863aa45706a80cdcc0519d3d09cd6303f4))

  Add optional GPU acceleration for MMseqs2 searches through the GPU
  profile, including GPU database preparation, validation, and per-database
  CPU exclusions.

  Integrate CPU and GPU searches with the shared batching workflows,
  size-based resource allocation, and executor job arrays. Update pipeline
  configuration, schema, documentation, and tests.

- Dynamically allocate resources based on size, remove slurm config ([463ebf2](https://github.com/BortonWrightonLabs/DRAM/commit/463ebf27e2d671b3009ee67b3560c305d36ebc4f))

  - Dynamically bucket CALL_GENES, QUAST, HMM_SEARCH, and MMSEQS_SEARCH tasks by input workload size.
  - Add opt-in, resource-uniform job arrays for bucketed CALL_GENES, HMM_SEARCH, and MMSEQS_SEARCH tasks, BREAKING CHANGE:Replace the built-in site-specific Slurm configuration with a minimal `slurm` profile and user-supplied cluster configuration. Replace tier-specific resource parameters with `max_cpus`, `max_memory`, and `max_time` caps, and rename `array_size` to `job_array_size`.


- Add job batching for call, rna, and db scans ([e2be421](https://github.com/BortonWrightonLabs/DRAM/commit/e2be421d327ec50e159ee78f3143e834eb0f9c27))

  Input batching for CALL, rna scan and mmseqs and hmmer search,
  inputs can be batched together with inputs above a certain size
  being ran on their own job. This is allows users to batch inputs
  in situations when a SLURM queue is very full and scheduling
  many small jobs is difficult. In this siutation, it might be
  better to batch them together for when they do get scheduled.



## 2.0.0-beta36 - 2026-08-11

[144002b](https://github.com/WrightonLabCSU/DRAM/commit/144002b7b7938db8c1d51f0559641585fb706376)...[98a3adc](https://github.com/WrightonLabCSU/DRAM/commit/98a3adcc19926e53da38b0831ee14e0a384d7e7a)

### Bug Fixes

- Update diamond to fix hang problem ([1c4a8cf](https://github.com/WrightonLabCSU/DRAM/commit/1c4a8cfcecf9b7268fffe1513819870b872e22ee))

  Update rundbcan easysubstrate and pin diamond to 2.2.5.
  In diamond 2.2.3 they mention fixing a problem with hanging sometimes,
  pinning diamond above that seems to eliminate the occassional dbcan
  hang problem.



### Features

- Update BGC rules ([5f1747b](https://github.com/WrightonLabCSU/DRAM/commit/5f1747b31852e3fd53d1157e0a6b2f4b1190aaa7))



## 2.0.0-beta35 - 2026-08-10

### Features

- Update to BGC Rules [7607d5c](https://github.com/WrightonLabCSU/DRAM/commit/7607d5c6cc79a32a72c4b23625113263c7ede482)...[b440963](https://github.com/WrightonLabCSU/DRAM/commit/b4409636f80734aa159295d7819680c929a115d0)

## 2.0.0-beta34 - 2026-07-31

[4c469d7](https://github.com/WrightonLabCSU/DRAM/commit/4c469d73a9e1f9dc942802e42d14fcc6255c6fd4)...[4c051ec](https://github.com/WrightonLabCSU/DRAM/commit/4c051ecfd70bdf58a274eee68d06052b140c071d)

### Features

- Update trait rules with tax ([3d54a95](https://github.com/WrightonLabCSU/DRAM/commit/3d54a95560f517e7ad9b5f50d979a5c19093bf9d))


- Add gut rules ([4c051ec](https://github.com/WrightonLabCSU/DRAM/commit/4c051ecfd70bdf58a274eee68d06052b140c071d))



## 2.0.0-beta33 - 2026-07-27

[eadadea](https://github.com/WrightonLabCSU/DRAM/commit/eadadeaa4b282e35f1fa779289716e2d188316b5)...[7ae8c45](https://github.com/WrightonLabCSU/DRAM/commit/7ae8c4569b54832fe1585250b3c2ee9b4931ecff)

### Features

- Update and add new ecosystem summaize sheets ([c718b7f](https://github.com/WrightonLabCSU/DRAM/commit/c718b7f4feffe3ce2eccdcab7a4a23a5df54fc4f))

  Update eng_sys sheet
  Add new gut, marine, and biogeochemical sheets


- Add new ecos sheets from viz update ([1ae7ac2](https://github.com/WrightonLabCSU/DRAM/commit/1ae7ac21723468269bc2a23700c188c2b6ed511e))

  Add marine, eng_sys, and bgc to viz sheet options



## 2.0.0-beta32 - 2026-07-16

[42dad45](https://github.com/WrightonLabCSU/DRAM/commit/42dad45e8321853fd58b560966a7481b60725f6c)...[bae4593](https://github.com/WrightonLabCSU/DRAM/commit/bae459344a64b0ad29ad2aac9756dcd8a696bfec)

### Bug Fixes

- Update vix for mapping fixes, and dram cli inputs ([2fc9d76](https://github.com/WrightonLabCSU/DRAM/commit/2fc9d769cd6d1595f2a437a3e024b6ae620bcac8))

  Update DRAM cli inputs for running annotationis stand alone,
  input genes with mapping options, and mapping option overrides

  Update viz package for bug fixes

  Update NF container tags for updated apptainer and singularity versions.
  Adds extra apptainer/singularity URIs for container image resolution.


## 2.0.0-beta31 - 2026-07-09

[c065dce](https://github.com/WrightonLabCSU/DRAM/commit/c065dce9a431c6fda55ab0e4a6b464fdbf0c194c)...[ccb7d35](https://github.com/WrightonLabCSU/DRAM/commit/ccb7d35714fd325767a176a6802c75ada613f092)

### Features

- Update Rules and rule parsing ([ccb7d35](https://github.com/WrightonLabCSU/DRAM/commit/ccb7d35714fd325767a176a6802c75ada613f092))

  Update ag rules, ag product

  Update taxonomy parsing to allow taxonomy rules

  Update rule parsing to allow count based rules

  Update visualization to allow metaT mapping input and mapping heatmaps


## 2.0.0-beta30 - 2026-05-28

[c065dce](https://github.com/WrightonLabCSU/DRAM/commit/c065dce9a431c6fda55ab0e4a6b464fdbf0c194c)...[745c873](https://github.com/WrightonLabCSU/DRAM/commit/745c873d3d6842ce4cf8b28dfac5c737a6d93a07)

### Bug Fixes

- dbcan now passes threads argument fix ([7962c4b](https://github.com/WrightonLabCSU/DRAM/commit/7962c4b017967cfe11a57772e9a339cbd9225ad4))


- Add retry on dbcan for io concurrency problem ([7409a1b](https://github.com/WrightonLabCSU/DRAM/commit/7409a1b8952442564d577cf4db0308c0e1bd1b2b))



### Features

- Update ag summarize and visualize rules ([e040bfd](https://github.com/WrightonLabCSU/DRAM/commit/e040bfdae7a8267599877ae3fbd266aee4349850))


- Update summarize topics rules ([91e3a32](https://github.com/WrightonLabCSU/DRAM/commit/91e3a32d72d3b8fa979a32341017fb481513bcbe))



## 2.0.0-beta29 - 2026-05-22

[90dfef6](https://github.com/WrightonLabCSU/DRAM/commit/90dfef6f445011f23f4e54cdd9fff3d01f7c4d20)...[88a6fef](https://github.com/WrightonLabCSU/DRAM/commit/88a6fef1bf786666ee0755bd8d7410202e3ce4d9)

### Bug Fixes

- Fix use_* options ([3437cac](https://github.com/WrightonLabCSU/DRAM/commit/3437cac189099db170d9348300e9d6e581327b69))


- Fix bugs in format_kegg_database.py ([743bf8e](https://github.com/WrightonLabCSU/DRAM/commit/743bf8e8a038c13f361aad3be4ead4e543298436))

  1. Fix MMseqs2 output database name (kegg.mmsdb, not kegg.<date>.mmsdb)
     - The database was written as kegg.<download_date>.mmsdb but
       modules/local/annotate/mmseqs_search.nf expects the file to be named
       exactly kegg.mmsdb (it constructs the path as ${db_name}.mmsdb where
       db_name is the parent directory name "kegg"). The date suffix caused a
       "No such file or directory" error at annotation time.

  2. Fix --skip_gene_ko_link argparse definition
     - Using `type=bool` does NOT work as a flag: argparse passes the string
       "False" / "True" to bool(), and bool("False") == True. Replaced with
       `action="store_true"` so the flag behaves as intended.


- Two bugs in format_kegg_db.nf ([3afbce8](https://github.com/WrightonLabCSU/DRAM/commit/3afbce83192f05c8c9e2d16744828fc04bd2642f))

  1. Replace container that lacks mmseqs2
     - FORMAT_KEGG_DB used python_scikit-bio_scipy which does not include
       mmseqs2. The process calls mmseqs createdb / createindex, so it fails
       immediately with "No such file or directory: mmseqs". Replaced with
       python_pandas_hmmer_mmseqs2_pruned, which already carries mmseqs2 and
       is used by other annotation processes in the pipeline.

  2. Fix bash condition for skip_gene_ko_link
     - The Nextflow value passed to the process is the string "0" or "1"
       (see dram.nf). In bash, `if [ "0" ]` evaluates to TRUE because any
       non-empty string is truthy. FORMAT_KEGG_DB therefore always ran the
       --skip_gene_ko_link branch, ignoring the gene_ko_link file.
       Fixed with an explicit string comparison:
         if [ "${skip_gene_ko_link}" = "true" ]
       (see companion fix in workflows/dram.nf)


- Pass boolean string to FORMAT_KEGG_DB skip_gene_ko_link ([f4b2394](https://github.com/WrightonLabCSU/DRAM/commit/f4b23944e345b0f0834923c981b4a971736073a8))

  The companion fix for the bash condition in format_kegg_db.nf requires
  that skip_gene_ko_link be the string "true" or "false" rather than the
  integer 1 or 0.

  In bash:
    `if [ "0" ]`   -> true  (non-empty string)
    `if [ "false" ]` -> true  (still non-empty - also wrong)

  The correct pattern used in format_kegg_db.nf is:
    `if [ "${skip_gene_ko_link}" = "true" ]`

  which requires this value to be exactly the string "true" or "false".
  Changed `params.skip_gene_ko_link ? 1 : 0` to
  `params.skip_gene_ko_link ? "true" : "false"`.


- Rgi no longer outputs temp dir ([7fe178e](https://github.com/WrightonLabCSU/DRAM/commit/7fe178ee18bbdcd77298bb86ebb6c09b38372ce7))

  rgi was outputting a temp/ dir to the outdir, and if multiple
  process ended at the same time and tried to write the same
  directory name, it could cause an error.
  We don't need this dir, so I am just not writting it to the
  outir.


- Antismash,rgi,dbcan run with called_genes ([f54f848](https://github.com/WrightonLabCSU/DRAM/commit/f54f848e512c1c902b63d9c5402fe0d1f6ea2ea8))

  antismash,rgi, and dbcan3 were erroring out when ran with called_genes
  because of the way the logic was implemented. Redid the logic to define
  allow the input channels to be created conditionally or be empty to skip
  certain processes when needed.

  Cleaned up some code around rename that was involved with this and
  allowed input .fna files to be renamed as well.

  Generate gff file from input .faa file by default since it is needed for
  some new databases and it is a very quick process.



### Features

- Update dbcan to dbcan3 using run_dbcan tool ([0811137](https://github.com/WrightonLabCSU/DRAM/commit/08111371627e96f8f8ac081711c74883e947190f))

  Using the run_dbcan tooling, update our use of dbcan from
  dbcan2 to dbcan3. We will use the easysubstrate call to run the
  entire run_dbcan pipeline. This initial step just consumes the first
  stages output and does not include the CGC or easysubstrate in our
  annotation or summarize.

  Add parsing for run_dbcan output to incorporate into raw-annotations.tsv

  Add ability for dram to check DB version with added version file. This
  is an optional, per database add-on that is currently only being used
  with dbcan to ensure users are updated to dbcan3.


- Update sum topics to new sheet form ([3f1eef4](https://github.com/WrightonLabCSU/DRAM/commit/3f1eef48805f54780c284d5a426797aa9184288b))

  Update summarize topics to use assimilation_and_cofactor_metabolism,
  cellular_machinery, energy_acquisition_bioenergetics, and
  environmental_interaction_and_adaptation sheets. Each sheet
  gives out a excel sheet of their own.


- Accept gzip-compressed fasta input ([f397b4a](https://github.com/WrightonLabCSU/DRAM/commit/f397b4a3ea8c6d7e0749d3d4095c87271b423c54))

  Adds a small DECOMPRESS_FASTA module (`reformat.sh` from the bbmap
  container that other modules already use) and routes only `.gz`
  inputs through it via a channel branch on the `.gz` suffix. Plain
  fastas pass through unchanged.

  Sample-name normalisation strips both the trailing `.gz` (if present)
  and one of `.fa`/`.fna`/`.fasta` so `sample.fa` and `sample.fa.gz`
  yield the same downstream name. Outputs are identical regardless of
  input compression.

  Default `--fasta_fmt '*.f*'` already matches both plain and `.gz`
  files; schema description updated to mention this explicitly., Files:modules/local/rename/decompress_fasta.nf  (new, 20 lines)
  workflows/dram.nf                          (channel branch + mix)
  nextflow_schema.json                       (description updates)


- SLURM job-array submission for per-sample fan-out stages ([f3ef6eb](https://github.com/WrightonLabCSU/DRAM/commit/f3ef6eb915b6d34832a1d469370c507a945ad48f))

  Adds two params and a withName directive so multi-sample runs on SLURM
  collapse N sbatches into one job array per stage, sparing fair-share
  priority on shared clusters:

    params.array_size  (default 0 — disabled; local-executor safe)
    params.queue_size  (already existed; default 10)

    process {
        withName: 'DRAM:ANNOTATE:CALL:.*|DRAM:ANNOTATE:DB_SEARCH:.*|DRAM:ANNOTATE:QC:COLLECT.*' {
            array = params.slurm ? params.array_size : 0
        }
    }

  The directive is gated on params.slurm so the local / standard executor
  always sees array = 0 (a no-op) — only --slurm runs honour the user's
  array_size override. The selector covers every per-sample fan-out stage
  (CALL, DB_SEARCH, and any current or future QC:COLLECT_* subworkflow).

  Same Nextflow #6108 caveat applies — intermittent ConcurrentModification-
  Exception when arrays combine with Singularity, recoverable via -resume.



### Refactor

- Lowercase `channel` factory across subworkflows + workflows ([21e5cb8](https://github.com/WrightonLabCSU/DRAM/commit/21e5cb8f54375993a35bd2651b265b15a4bb3d1f))

  DSL2 prefers the lowercase `channel` factory function over the
  `Channel` class qualifier — both work but the lowercase form is the
  documented default and is a one-character net win on every line that
  constructs a channel. Pure cosmetic refactor, no behaviour change.

  Touches all sites currently using `Channel.empty`, `Channel.fromPath`,
  etc. across:

    subworkflows/local/{call,collect_rna,db_search,merge,qc,
                        utils_nfcore_dram_pipeline}.nf
    workflows/dram.nf



### Cleanup

- Remove old files ([1859170](https://github.com/WrightonLabCSU/DRAM/commit/1859170af162b37737b9e616cdbc3964694812ef))



## 2.0.0-beta28 - 2026-04-15

[cdfe210](https://github.com/WrightonLabCSU/DRAM/commit/cdfe210ca64eb95baf6f1acedb62f91b74630181)...[e07cd74](https://github.com/WrightonLabCSU/DRAM/commit/e07cd74e8d60fca7513f645c04d0956760c74768)

### Features

- Add antiSMASH, CARD, RGI, TCDB ([8d08d1f](https://github.com/WrightonLabCSU/DRAM/commit/8d08d1f9d54fb139eb53587754e569c4317ddc37))

  Add antiSMASH nextflow module, right now just collect antismash
  raw output while we work on incorporating raw output into
  larger pipeline
  Add rgi nextflow module, right now like antiSMASH, only
  collect raw output while we work on incorporating
  ADD CARD db processing with mmseqs
  ADD TCDB processing with mmseqs

- Add DRAM DB HMMs = ([e07cd74](https://github.com/WrightonLabCSU/DRAM/commit/e07cd74e8d60fca7513f645c04d0956760c74768))

  Add DRAM team curated HMM database as new annotation db option.
  Work in progress and testing database, but can be found on GLOBUS.

## 2.0.0-beta27 - 2026-03-18

[f03804b](https://github.com/WrightonLabCSU/DRAM/commit/f03804bca43b15e55731316c00b1c34ac328c62c)...[7d9a12d](https://github.com/WrightonLabCSU/DRAM/commit/7d9a12d225c577a6b2fb0c4d7b1ba60a5588e1e8)

### Features

- Add a test version of dbcan3 to compare against dbcan2 ([efb3cc2](https://github.com/WrightonLabCSU/DRAM/commit/efb3cc23a5478f85e449099ec37285138cc5f8b7))

  dbcan3 and dbcan3-sub test versions, will run both if run_dbcan3
  option is present.

- Switch hmmsearch to using PyHMMER search ([7d9a12d](https://github.com/WrightonLabCSU/DRAM/commit/7d9a12d225c577a6b2fb0c4d7b1ba60a5588e1e8))

  PyHMMER has better parrallelism support, directly calling
  the lower level C bindings for HMMER and rewriting how
  it parallelizes. This means that when you had cpus=4 arg, it can
  1/3 of the walltime with the exact same result.

## 2.0.0-beta26 - 2026-03-09

[605d4f5](https://github.com/WrightonLabCSU/DRAM/commit/605d4f5d619d9f373352c8f400128066edcf58ef)...[91edea7](https://github.com/WrightonLabCSU/DRAM/commit/91edea7e6974be47da036f0f8af247d3d033326a)

### Features

- Add ag heatmap output ([91edea7](https://github.com/WrightonLabCSU/DRAM/commit/91edea7e6974be47da036f0f8af247d3d033326a))

  Update dram_viz version to support new ag viz rules format.
  When users run ag summarize, output ag visualization.
  Add parameters to pass in custom rules sheets.

### Package

- Add pre-commit for lint/formatting and lint/format package ([c7c030a](https://github.com/WrightonLabCSU/DRAM/commit/c7c030ab49b72ab112c579d0653c629a24f9281a))

## 2.0.0-beta25 - 2026-03-04

[c95aa83](https://github.com/WrightonLabCSU/DRAM/commit/c95aa83c8164531af536a818359ea807cc44de67)...[d8d3cb8](https://github.com/WrightonLabCSU/DRAM/commit/d8d3cb85e5c6ca743272d7c03b0b4d78878c4280)

### Bug Fixes

- Bugfixes for using input_genes parameter ([d8d3cb8](https://github.com/WrightonLabCSU/DRAM/commit/d8d3cb85e5c6ca743272d7c03b0b4d78878c4280))

- Skip tRNA and rRNA when using input_genes unless trna and rrna
  input sheet provided since they require raw fasta file to produce.
- new parse_faa file to generate called_table summary file
  that leave error message on non-zero exit code telling people
  to check the headers metadata in case they don't match with prodigal
  output metadata.
- use the same parsing code parse_faa.sh from above to generate
  sumamry table for DRAM if using input_fasta and input_genes so
  less likely of bug in one spot isn't noticed if other is working.
- fix bugs where downstream stuff would pass dummy sheet to summarize
  and then that wouldn't properly handle it
- add ability to rename headers with input_genes with --rename flag
  with rename_headers.py script and rename_proteins.nf

## 2.0.0-beta24 - 2026-02-03

[3659fda](https://github.com/WrightonLabCSU/DRAM/commit/3659fdaa0f9779108840e3bbf97c6d196b37a7d3)...[32d0527](https://github.com/WrightonLabCSU/DRAM/commit/32d05274be6eaeaed48de6bb5a047bd67f21fea1)

### Bug Fixes

- Bugfix for excel saving when rrna or trna are None ([32d0527](https://github.com/WrightonLabCSU/DRAM/commit/32d05274be6eaeaed48de6bb5a047bd67f21fea1))

## 2.0.0-beta23 - 2026-02-01

[348e276](https://github.com/WrightonLabCSU/DRAM/commit/348e2764de7b666c0f6dcc1d82deea67d96e439b)...[852e0ae](https://github.com/WrightonLabCSU/DRAM/commit/852e0ae18ae5976e8594e8f68ed1938f7eafce9d)

### Features

- Add new DRAM rule parser submodule for traits and distill ([5e9a088](https://github.com/WrightonLabCSU/DRAM/commit/5e9a08872b590c3ac372047db46ddbaa946b8814))

  New python Lark base rule parser that defines rule grammer
  for traits grammer that can be reused for distill and product.
  This rule parser is more accurate and less error prone than
  the older traits parser completely custom coded. THis fixes
  a number of bugs where things were being double counted and not
  parsed correctly. This also allows distill, traits, and product
  eventually to all use the same rule parsing code. Rule parsing
  documentation can be found in docs/rules_parser.md or
  https://dramit.readthedocs.io/en/latest/rules_parser.html

  Rule parser is implemented with polars instead of Pandas for a
  few reasons. It is a bit faster, and it allows lazy query planning.
  The annotation df is not currently lazy (eager rn), but with plans
  to allow it to be lazy. Lazy DataFrames can be more memory efficient
  by only loading the data/columns needed, and doing query optimization
  to speed up and require less memory for intermediate steps.

- Update summarize eco Ag sheet to newly developed Ag sheet ([4937f1c](https://github.com/WrightonLabCSU/DRAM/commit/4937f1ce846b3910e5fe18264f9daca8221dd207))

- Add carbon rules to traits, save traits as excel sheet ([02de665](https://github.com/WrightonLabCSU/DRAM/commit/02de6657261fb5517b3df20985285a6b2b392fa7))

### Package

- Package cleanup. Removing old files and cleanups ([c6bae64](https://github.com/WrightonLabCSU/DRAM/commit/c6bae64a787623721ff402a38afd94bab63eb12d))

## 2.0.0-beta22 - 2025-12-17

[64da24e](https://github.com/WrightonLabCSU/DRAM/commit/64da24e51367feaffe2f643dfbb0aa602e28c5c5)...[0933424](https://github.com/WrightonLabCSU/DRAM/commit/093342450e6e49c1a706cdf2c181bd931bab7a6d)

### Bug Fixes

- A_rank from info sheet for hmm parse now parse properly ([0933424](https://github.com/WrightonLabCSU/DRAM/commit/093342450e6e49c1a706cdf2c181bd931bab7a6d))

## 2.0.0-beta21 - 2025-12-15

[3648a77](https://github.com/WrightonLabCSU/DRAM/commit/3648a77ee93cb0e5c72dee5cf3d1b6b4a38a834e)...[1106003](https://github.com/WrightonLabCSU/DRAM/commit/1106003daaab6bea519132c5232cf62c54be2a9b)

### Bug Fixes

- Rrna scan e_value and strand column order fix ([e23d09f](https://github.com/WrightonLabCSU/DRAM/commit/e23d09fc90ee3c7671a6f49a5b1d95e3a6875503))

- Traits and vis can now be ran with w/o summarize ([51f7763](https://github.com/WrightonLabCSU/DRAM/commit/51f77632f1093591785ee293f5e524cbb60270ce))

  traits and visualize if ran with annotate and without
  summarize would error ebcause of a use before definition
  error. This fixes that.

- Hmm parsing now takes top hit consistently ([1106003](https://github.com/WrightonLabCSU/DRAM/commit/1106003daaab6bea519132c5232cf62c54be2a9b))

  In the translation from DRAM1->2 and moving to nextflow,
  the code to take the tophit for the hmm search had a couple
  bugs in it depending on the hmm db. It would sometimes
  take just the first hit outputted in the data sheet,
  it would calcuate the bitscore wrong, and it wouldn't
  do the info sheets right (since it was calculating bitscore
  wrong).
  Now it reports both full sequence bitscore and domain bitscore.
  It takes the top it and also reports all other hits as well.
  All of this is done in a generic way so that adding generic hmm
  support will be trivial for next release after we fix this bug
  Also add support for metals hmm DB.

### Testing

- Add integration test for summarize ([7411f82](https://github.com/WrightonLabCSU/DRAM/commit/7411f82e6cf016beb94d52996db0559648b2a38f))

## 2.0.0-beta19 - 2025-11-21

[3c20b59](https://github.com/WrightonLabCSU/DRAM/commit/3c20b59f74e7af1a78993e8e91f31a4d8390ecd6)...[79dd74d](https://github.com/WrightonLabCSU/DRAM/commit/79dd74db3e60e1b6b3f84d8a691a5f37b4365e80)

### Bugfix

- Fix distill bugs with genome stats, and metabolism summary ([419322b](https://github.com/WrightonLabCSU/DRAM/commit/419322b0d3b54ccc98d4540f94689b69c687ee42))

  genome_stats would error out if certain arguments were not provided.
  Also fixed that the metabolism summary was adding extra columns to
  some tabs that were needed.
  Also fixed that quast stats were not being passed to distill script

## 2.0.0-beta18 - 2025-11-21

[756904d](https://github.com/WrightonLabCSU/DRAM/commit/756904df36a390847945c07aa33a6741d160ab82)...[763f71f](https://github.com/WrightonLabCSU/DRAM/commit/763f71f3baa20b14dc3bcb42a25cca4805f71e71)

### Bug Fixes

- Add back in genome_stats, fix trna counts ([8db49d1](https://github.com/WrightonLabCSU/DRAM/commit/8db49d1122fc5196b24201ffdf8130cdd816e456))

  genome_stats.tsv have been absent in DRAM2, re-add them back
  in.
  Also fix the tRNA count in the genoma_stats as mentioned in #348.
  This fixes #348.
  Add quast stats to genome stats as well.

- Small bgfixes for namespace errors, error messages, and cli ([a08a37c](https://github.com/WrightonLabCSU/DRAM/commit/a08a37c03e19ccab95f7316cd20d8e75fe381af8))

### Package

- Restructure output folders ([7b66599](https://github.com/WrightonLabCSU/DRAM/commit/7b665991b602dd8acc5611f1a5b54b15e0906df4))

  Restructure output folders to mainly ANNOTATE, SUMMARIZE, and VISUALIZE

- Rename distill to summarize ([f902264](https://github.com/WrightonLabCSU/DRAM/commit/f902264072c38350aaac7e77281862f30b58a604))

  Moving and aliad distill to summarize.
  Move call under annotate and automatically run call when annotate
  and input_fasta set.
  If summarize is set, run all distillate sheets, you can still
  manually set individual distillate sheets the old way.
  Add QC flag to run QC steps like collect_rna steps, taxa, and others
  instead of having collect_rna run automatically., BREAKING CHANGE:API changes to move towards using summarize instead
  of distill, visualize instead of product, traits indead of adjectives,
  and automatically use call when annotate with input_fasta. QC only ran
  when directed instead of automatically now as its own flag now.

- Cleanup and remove outdated files ([89b563c](https://github.com/WrightonLabCSU/DRAM/commit/89b563c58438af6dff16733de9f5f5225775035d))

- Add full_mode to profiles to run all options ([d7c55bc](https://github.com/WrightonLabCSU/DRAM/commit/d7c55bcae52f52827e917f40bb72d3c6a99b18b7))

  if you run -profile full_mode, runs all dbs and pipelines steps.
  This is a convenient shorthand.
  Also add ability to specify annotation dbs as comma seperated
  with --annon_dbs, ex: --annon_dbs kegg,merops instead of
  --use_kegg --use_merops. These option names are still subject to
  change

- Update MMSEQS2 and API documentation ([895ba8e](https://github.com/WrightonLabCSU/DRAM/commit/895ba8e0e52f2dc2afb6e47ab028f55f2f515cea))

  Update MMSEQS version from 13 to 18, which should result in a
  major speedup.
  Update some other dependencies in the annotate state as well.
  Update API documentation and usage instructions

## 2.0.0-beta17 - 2025-09-23

[1ede0d5](https://github.com/WrightonLabCSU/DRAM/commit/1ede0d53641fdd286218ea3a4b5c6a832b951905)...[ab7b133](https://github.com/WrightonLabCSU/DRAM/commit/ab7b1330ca290887d7b8d435c9b135355980689e)

### Bug Fixes

- Allow calling quast with arbitrary large no of inputs ([e965d31](https://github.com/WrightonLabCSU/DRAM/commit/e965d3100f3543aebc6d24e6a6e186522e456c09))

  Quast requires passing inputs as a space seperated list of files,
  instead of a dir or other methods. This can run into ARG_MAX limits
  So change it to passing a glob, such as `*.fa` instead. This should
  fix the problem. We might need to move to batching at some point
  for performance reasons.

### Features

- Rename ID col in GFF file ([690cff7](https://github.com/WrightonLabCSU/DRAM/commit/690cff78c978d40f5e814a2949c23ce5a8549116))

  In the Prodigal GFF file, the metadata ID field is a generated
  unique ID that is in the format 1_1, 1_2, 2_1, 2_2, etc.
  This is a problem if people concatenate all the GFFs together since
  then the unique IDs aren't unique. In DRAM1, the IDs were repalced
  with the SeqID_Genenumber. So that is what we are doing here

  We also replaced the python script that parsed the GFF into a summary
  TSV for later use in DRAM2 into a tsv and replaced with with bash
  parsing. Which benchmarking showed to be around 10-50 times faster.

## 2.0.0-beta16 - 2025-09-17

[216f992](https://github.com/WrightonLabCSU/DRAM/commit/216f99253b1fbdb2d00e70ccabeb35d71f55ab91)...[47e3eaa](https://github.com/WrightonLabCSU/DRAM/commit/47e3eaad03d476596725e3d6a398b68184e094e1)

### Features

- Add nf-test ([6f801af](https://github.com/WrightonLabCSU/DRAM/commit/6f801af84314424d1d3e5b1df083e36e59605f10))

  Add nf-test to check DRAM2 vs DRAM1 output
  as well as a way to snapshot test DRAM2 changes
  for major changes in the future.
  First tests include annotation.tsv checks and fixes.

### Bug

- Fix TRNA_COLLECT and COMBINE_ANNOTATIONS for large # inputs ([319ba9b](https://github.com/WrightonLabCSU/DRAM/commit/319ba9b7b54e756cab09c76eb3b412f93d6e7da9))

  rewrite TRNA_COLLECT to use pandas vectorized functions instead of
  embedded for loops to significantly streamline creation of
  collected_trnas.tsv with large # of inputs. Now instead of taking
  hours or days, it will run in seconds or minutes.

  rewrite COMBINTE_ANNOTATIONS to take directories of inputs instead
  of a cli list of files so that when you have thousands and
  thousands of mags or assemblies you don't run into your system's
  ARG_MAX.

## 2.0.0-beta15 - 2025-08-27

### What's Changed

- Bugfixes with passing in already called genes by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM/pull/439
  - Bugfixes with passing in rrna sheets and trna sheets
  - Bugfixees for namespace errors for starting from called genes that caused runs to crash
- Add in non hit genes back into raw annotations like they were in DRAM1 by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM/pull/439
- Allow job limits (cpu, mem, time) be controlled by config by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM/pull/440
- Add adjectives CAZy parsing and ability to pass in custom rules sheet by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM/pull/441

## 2.0.0-beta13 - 2025-07-29

### Bug Fixes

- Fix bug with combine annotations nf getting files not as paths (and not getting staged properly) ([06b5294](06b5294c25d6890ca2cef74d31bb899150177190))

### What's Changed

- Fix issues with combine annotations and distill sheets binding issues, by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM/pull/436
- Package/update nf core template by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM/pull/437

## 2.0.0-beta12 - 2025-07-08

### What's Changed

- Fix bug where merops annotation didn't extract family and distill didn't have family to use by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM/pull/433

## 2.0.0-beta11 - 2025-06-11

### What's Changed

- Add slurm_node config option (nodelist) by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM/pull/429

## 2.0.0-beta10 - 2025-06-07

### What's Changed

- Feature/adjectives MVP - Add in adjectives minimum viable product by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM/pull/423
- Add a contributing docs page by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM/pull/424
- Bugfix/merops in distill not correct - Merops wasn't showing up in Distill, revert distill implementation to DRAM1 code by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM/pull/428
- Bug discovered with Pfam annotations and distill in DRAM2, Pfam has been disabled for the time being and will be reenabled in the next release or two.

## 2.0.0-beta9 - 2025-05-22

### Bugfix

- In the last version of DRAM2, due to column renames not making it to dram_vix, cazy (dbcan), merops, and pfam all were not being process correctly from DRAM2's annotation file. This led to them just not showing up in the resulting product. Now they should show up, but still have support for the older format that is outputted in DRAM1.
  - Update dram_viz to 0.1.7 because of product bugfix about column names. See dram_viz [release 0.1.7](https://github.com/WrightonLabCSU/dram-viz/releases/tag/0.1.7)

## 2.0.0-beta7 - 2025-05-12

### What's Changed

- Prodigal mode update and quast L50 output by @madeline-scyphers in 0a82b03ea577debd5d83d0e355c61a53697f69ad
- Add camper distill option by @madeline-scyphers in 9d0f087362a6371686015451c6c6da779df16fe0
- Add check for kegg,ko,dbcan, or merops when running distill by @madeline-scyphers in 8bfbe3146dd8d00a445d70303e757ef186171253
- Update distill sheets by @jmikayla1991 in f2b5d74e7cf82251575ed99e87174247d68127e5 and e6c82c48f5a03abb1f6b9c9248b037c4dc4ec264 and 2e860f5b5a07b8a5afe4d0287ba9dd90a0c82d7f
- Docs/add sphinx by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM/pull/414
- Update sphinx theme by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM/pull/415
- Update config for nf-schema and readthedocs by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM/pull/418

## 2.0.0-beta6 - 2025-04-03

### What's Changed

- Replace sample with input_fasta for output by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM/pull/404
- Changing rename to run all fasta at once instead of 1 at a time by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM/pull/406
- Package/refactor for older nextflow by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM/pull/407
- Docs/update docs for new refactor by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM/pull/409
- Package/restructure to nf core style by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM/pull/410

### BREAKING

Old DRAM2 config no longer works, please replace with new DRAM2 config

### Summary

Move to [nf-core](https://nf-co.re) style nextflow structure. Allowing more flexibility, easier user deployment on different HPC environments and easier user customization (such as customizing memory and time per job easier). Other benefits include a community of support, developed Nextflow tools and plugins that we can and are now tapping to. Easier testing. Already written instition HPC configs, and more.

- [Add nf-core assets for slack report emails, etc.](https://github.com/WrightonLabCSU/DRAM/commit/f6ffbb2848048a63ed86f0ea7db38042d7f5a7e7)
- [Simplify annotate NF workflow](https://github.com/WrightonLabCSU/DRAM/commit/3b625a8021d6d2a5ae05cbebaa7aad9cdcf2f66d)
- [Replace sample with input_fasta for output](https://github.com/WrightonLabCSU/DRAM/commit/e61535daeeb20f81e875c2359a4931104f4e2820)
  in DRAM 1, output (like raw-annotations) like had the column fasta
  in DRAM 2 it was renamed to sample, which is incorrect since it isn't
  the sample, it is the fasta. Reverting it to fasta like in DRAM 1
  is a bit more logistically difficult because a large number of
  nf processes (nf functions), and some python files use fasta
  for the fastas file paths. So replacing sample with fasta
  would cause collisions, and therefore we would need to first
  replace all fasta keyworks with something like fasta_path
  and then all sample with fasta. This route was easier
  and probably less likely to introduce bugs.
- [Changing rename to run all fasta at once instead of 1 at a time](https://github.com/WrightonLabCSU/DRAM/commit/2c3445195332cb8bff675f3d43d5579d3d3d5a13)
  rename currently runs 1 fasta at a time which means for things
  like slurm it submits 1 job per fasta. rename takes in the realm
  of seconds. It is much more efficient to batch them together.
- [downgrade nf-schema to 2.0.1 so nextflow can be down to 23 or even 22…](https://github.com/WrightonLabCSU/DRAM/commit/2033031709749b4e532cc40daa2448a0035425d0)
  … something so known users stuck on 23.something can use DRAM 2
- [Update rename for dependencies](https://github.com/WrightonLabCSU/DRAM/commit/e7a61a562638635716b53a9a7fe5198fad87a83e)
- [Update modules code to include wave seqera container](https://github.com/WrightonLabCSU/DRAM/commit/cc9b372f1aae59fa94aabcef3944d4d37e6077e2)
  using wave-cli, with cmd
  for every module in modules/local, then adding the outputted url to
  container outputer.url for the modules nextflow script, under the conda line.
  This allows users to not just use conda, but also containers, and we don't have to build them
  Ideally this would be added to a CI, but I haven't see where nf-core is doing that with a CI yet.
- [Add kegg formatting option](https://github.com/WrightonLabCSU/DRAM/commit/45bb6dfa5c421679840e861a4faf8b3b8e5664db)
- [Add processes to modules.conf](https://github.com/WrightonLabCSU/DRAM/commit/518c1dfc5760a940b34241f468f8e25cef61a724)
  Add processes to modules.conf to add publishDir information so they output
  their contents where I want them to.
  Also added process labels to processes so that NF knows cpus, memory, and time
  limits to give different processes.
- [Add slurm option to launch with slurm executor](https://github.com/WrightonLabCSU/DRAM/commit/a55cddf07936762cb980e16fcc9a4b2e136092b8)
- [Update README with some basic install instructions](https://github.com/WrightonLabCSU/DRAM/commit/0db581c820b5dabe41a5fb6469557f7e1f6b276c)

## 2.0.0-beta5 - 2024-11-05

[f415e92](f415e92fc55d228abcc1eeff911a79e09da35adb)...[42fdba0](42fdba01108598af073b048f12a6501f92de5b73)

Fix typo causing bug in main script

## 2.0.0-beta4 - 2024-11-05

[c94d0d4](c94d0d4c5010d9885506915e6c1b37d64f3c7f83)...[f415e92](f415e92fc55d228abcc1eeff911a79e09da35adb)

### What's Changed

- Give default to ch_distill_sql_script since it is used always in annotations by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM/pull/383
- Bugfix/path creation bug by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM/pull/385
- Feature/kegg pep directory by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM/pull/387

## 2.0.0-beta3 - 2024-10-15

### What's Changed

DRAM v2 is wrapped in Nextflow due to its innate scalability on HPCs and containerization, ensuring rigorous reproducibility and version control, thus making it ideally suited for high-performance computing environments. It was also containerized to give users the option to use with Docker, Singularity or other container runtimes, or still with Conda. Databases have also now been largely preformatted for users. All of this is part of the goal making DRAM easier to install and use, as well as easier to scale.

#### Pre Beta

- Nextflow initial wrapping
- DRAM package restructuring for Nextflow
- Database preformatting changes
- Containerization

### Previous Betas from old repo

#### Beta 1

- Removed hard-coded slurm node and slurm_queue in nextflow.config by @BioRRW in https://github.com/WrightonLabCSU/DRAM2/pull/1
- Dev by @BioRRW in #2 - https://github.com/WrightonLabCSU/DRAM2/pull/13
- Visualizations/make product by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM2/pull/12
- Dev by @BioRRW in https://github.com/WrightonLabCSU/DRAM2/pull/14
- Visualizations/docstrings by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM2/pull/15
- Add README to visualization package by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM2/pull/16
- Viz/move viz to installable package by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM2/pull/20
- Feature/kegg db formatting by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM2/pull/23
- Package/add docker file by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM2/pull/24
- Kegg formating, docker, visualization package, dev notes by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM2/pull/19

#### Beta2

- Replace many ./ paths with using NF's projectDir variable by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM2/pull/25
- Config/split config by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM2/pull/26
- Update docs with new install instructions by @madeline-scyphers in https://github.com/WrightonLabCSU/DRAM2/pull/27

#### Beta 3

- Move from DRAM2 name back to DRAM
- Moving DRAM Nextflow Configuration to split better between internal and user

<!-- generated by git-cliff -->
