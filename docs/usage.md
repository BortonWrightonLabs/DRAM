# DRAM Usage

DRAM2 accepts assemblies, predicted protein FASTAs, or existing DRAM annotations, depending on the selected steps. See the [installation guide](installation.md) for software, databases, and initial HPC setup, and the [Parameters API](params_doc.md) for all DRAM parameters.

## Basic command

This example calls genes from assemblies, annotates against KOfam, runs QC, and produces summaries, traits, and visualizations:

```bash
nextflow run BortonWrightonLabs/DRAM -r dev \
    --input_fasta /shared/project/genomes --outdir /shared/project/dram-results \
    --rename --annotate --anno_dbs kofam --qc --summarize --traits --visualize \
    -profile apptainer -c databases.config
```

Set the KOfam paths in `databases.config` as described in [installation](installation.md#2-prepare-a-launch-directory-and-databases). `--anno_dbs all` enables databases with existing configured paths and warns and skips missing paths; an incomplete existing database can still fail later. `--anno_dbs default` searches the set in `--default_anno_dbs`, and stops the run if one is missing; it is what `--annotate` searches when no database is chosen. Explicitly name databases to keep the annotation set predictable. Annotation from `--input_fasta` automatically calls genes; `--call` is useful when requesting gene calling on its own.

Examples use `-r dev` for DRAM2. Replace it with a DRAM2 tag or commit for a reproducible run. For a local or shared checkout, replace `BortonWrightonLabs/DRAM -r dev` with `/path/to/DRAM` and select the revision with Git.

## Custom configuration and parameters files

Nextflow options use a single dash, such as `-profile`, `-c`, `-params-file`, and `-resume`. DRAM parameters use a double dash, such as `--input_fasta` and `--max_memory`.

| Setting | Nextflow config (`.config`) | Parameters file (`.yml` / `.json`) | Command line |
| --- | --- | --- | --- |
| Input directory | `params.input_fasta = '/data/genomes'` | `input_fasta: /data/genomes` | `--input_fasta /data/genomes` |
| Per-task memory cap | `params.max_memory = '80.GB'` | `max_memory: '80.GB'` | `--max_memory '80.GB'` |
| SLURM partition | `process.queue = 'general'` | Set in a config | Load config with `-c` |
| Process resource overrides | `process { withLabel: ... }` | Set in a config | Load config with `-c` |
| Runtime and workflow profiles | Define under `profiles` | Select on the command line | `-profile apptainer,slurm` |

### Loading custom configs

A custom config adds to the pipeline configuration. Save only your overrides; the pipeline's own config and its includes are loaded automatically.

```bash
nextflow run BortonWrightonLabs/DRAM -r dev \
    -profile apptainer,slurm -c /shared/configs/cluster.config \
    -params-file run.yml
```

Normal Nextflow loading mechanisms all apply:

- Save a file named `nextflow.config` in the launch directory for automatic loading. This is the directory where you issue the command, which may differ from the pipeline checkout.
- Use `-c /path/to/custom.config` to add an explicitly named file, or `-c cluster.config,databases.config,resources.config` to combine files. Later files override earlier assignments to the same setting, subject to process-selector priority.
- Use `includeConfig '/shared/configs/cluster.config'` in another config. Relative include paths are resolved relative to the file containing the include.
- Use `$NXF_HOME/config` (normally `$HOME/.nextflow/config`) for user-wide defaults affecting all pipelines.

For assignments to the same config setting, precedence increases from user-wide config, to project config, to launch-directory config, to files passed with `-c`. Use lowercase `-c` for routine overrides. Uppercase `-C` ignores the normal config files, including DRAM's defaults and includes, so it is unsuitable for a small override file. See the [Nextflow configuration guide](https://www.nextflow.io/docs/stable/config.html#configuration-files).

### YAML and JSON parameters files

Save DRAM parameters as a top-level mapping without `params`, `--` prefixes, or Nextflow options. For example, `run.yml`:

```yaml
input_fasta: /shared/project/genomes
outdir: /shared/project/dram-results
rename: true
annotate: true
anno_dbs: kofam
qc: true
summarize: true
traits: true
visualize: true
max_cpus: 12
max_memory: '80.GB'
max_time: '24.h'
```

The equivalent JSON file, `run.json`, is:

```json
{
  "input_fasta": "/shared/project/genomes",
  "outdir": "/shared/project/dram-results",
  "rename": true,
  "annotate": true,
  "anno_dbs": "kofam",
  "qc": true,
  "summarize": true,
  "traits": true,
  "visualize": true,
  "max_cpus": 12,
  "max_memory": "80.GB",
  "max_time": "24.h"
}
```

Load either file with `-params-file run.yml` or `-params-file run.json`. YAML/JSON files contain literal values: Groovy expressions such as `80.GB` and `${launchDir}` are not evaluated there. Use quoted unit strings such as `'80.GB'` and absolute paths for files shared between projects. Relative input/output paths are interpreted from the launch directory, not from the parameters file's location. Comma-separated DRAM options such as `anno_dbs` should remain strings, for example `anno_dbs: 'kofam,camper'`.

DRAM parameter precedence is config defaults/overrides, then `-params-file`, then explicit `--parameter value` arguments. For example, this uses the settings in `run.yml` but writes to a different output directory:

```bash
nextflow run BortonWrightonLabs/DRAM -r dev \
    -profile apptainer,slurm -c cluster.config,databases.config \
    -params-file run.yml --outdir /shared/project/second-results
```

Keep `-profile`, `-c`, `-params-file`, `-work-dir`, and `-resume` on the command line. Parameters files are not loaded automatically. See the [Nextflow CLI guide](https://www.nextflow.io/docs/stable/cli.html#pipeline-parameters) for parameter-file behavior.

## Launching directly or in the background

The Nextflow driver must remain running while it submits and monitors tasks. Follow your cluster's policy: run it in a persistent terminal such as `tmux`, on an approved workflow host, or inside a SLURM driver job. A driver job must stay alive for the entire analysis and must be able to submit further jobs. Its resource allocation is separate from the CPU, memory, and time requested for DRAM tasks; size it for the workflow and your site's guidance rather than assuming a fixed 1 GB is sufficient.

`-bg` runs the Nextflow driver in the background and records output in the Nextflow log. It does not submit the driver to SLURM or bypass login-node policies and session cleanup. When running the driver inside a batch script, keep Nextflow in the foreground so the driver job waits for it to finish.

## Important Command-Line Options Explained

`--input_fasta`

Directory containing assembly FASTAs. Choose which files are read with `--fasta_fmt`, quoting wildcard patterns on the command line. See [Parameters API](params_doc.md) for more information.

`--outdir`

This is the desired output directory.

`--input_genes`

Directory containing predicted protein FASTAs. Gene identifiers must be unique across samples for downstream processing; use `--rename` if needed. Change the filename pattern with `--genes_fmt`. Supply matching nucleotide gene FASTAs when required by selected annotation tools; see `genes_fna_fmt` in the Parameters API. See [Parameters API](params_doc.md) for more information.


`--annotations`

If the user already has a DRAM2 annotations TSV file, in the correct format, they can provide these using this command-line option.

## Running on SLURM

Use `-profile apptainer,slurm` or `-profile singularity,slurm` and a site config defining the partition, account/QoS, and submission limits. The built-in `slurm` profile selects only the executor. Without it or an equivalent `process.executor = 'slurm'` setting, tasks use the local executor. A SLURM allocation for the driver alone does not configure task submission.

See [SLURM setup](installation.md#5-configure-slurm-on-an-hpc-system) for a minimal `cluster.config` and shared-storage requirements. Use `process.queue` for the partition and `process.clusterOptions` for extra options such as account, QoS, node constraints, or GPU allocation. Set CPUs, memory, and time with Nextflow directives, rather than duplicating them with `--cpus-per-task`, `--mem`, or `--time` in `clusterOptions`. For clusters requiring memory per CPU, Nextflow supports `executor.perCpuMemAllocation = true`. See the [Nextflow SLURM reference](https://docs.seqera.io/nextflow/reference/executor/slurm).

The [CPU example](configs/slurm_cpu.config) and [CPU/GPU example](configs/slurm_gpu.config) use placeholder partition, account, and QoS values. Save copies alongside your run files and replace those values for your allocation. Both set the executor directly and can be loaded by `-c`, `includeConfig`, or as a launch-directory `nextflow.config`; their filenames have no special meaning to Nextflow.

CPU tasks using Singularity and separately configured database paths:

```bash
nextflow run BortonWrightonLabs/DRAM -r dev \
    -profile singularity -c slurm_cpu.config,databases.config \
    -params-file run.yml -work-dir /shared/project/dram-work
```

CPU and GPU tasks using Apptainer:

```bash
nextflow run BortonWrightonLabs/DRAM -r dev \
    -profile apptainer,gpu -c slurm_gpu.config,databases.config \
    -params-file run.yml -work-dir /shared/project/dram-work
```

The CPU/GPU example routes `process_gpu` tasks to `gpu_partition` with a single-GPU request; ordinary tasks use `cpu_partition`. Replace both partition names, account and QoS placeholders, and GPU allocation syntax with settings accepted by your cluster. The built-in `gpu` profile selects GPU MMseqs searches and exposes GPUs to containers. Requesting a GPU in SLURM alone does not select the GPU search implementation. GPU runs also require suitable NVIDIA nodes/drivers and GPU-formatted database paths such as `kegg_gpu_db`; a CPU-formatted MMseqs database is not interchangeable. `--mmseqs_gpu_exclude_dbs` keeps selected databases on the CPU route. Large GPU database indexes may require increasing both the process memory request and `max_memory` beyond the template's example cap.

Configure database paths in `databases.config` and choose a runtime with `-profile`. Set partitions with `process.queue`, submission limits with `executor.queueSize`, and account/QoS/GPU flags with `clusterOptions`. A selector's `clusterOptions` value replaces the inherited string, so repeat any required account flag in both CPU and GPU settings.

`executor.queueSize` limits the executor's submitted task queue; `executor.submitRateLimit` throttles submissions. A process-specific `maxForks` limits concurrent tasks for that process. These settings are distinct from per-task resource caps, batching, and arrays.

## Resource caps and job arrays

DRAM chooses first-attempt CPU, memory, and time requests from the resource labels in `conf/base.config`, subject to resource caps and overrides. CALL_GENES, TRNA_SCAN, RRNA_SCAN, HMM_SEARCH, MMSEQS_SEARCH, and QUAST vary their requests according to input size. Mixed runs are separated into small, medium, and large task classes by `--resource_class_small_max_size` and `--resource_class_medium_max_size`.

`--resource_class_small_max_size` and `--resource_class_medium_max_size` set the inclusive upper limits of the small and medium classes. Larger inputs use the large class. Both limits must be positive, and the medium limit must exceed the small limit. Nextflow size units are binary: `200.MB` means 200 MiB.

Class thresholds control which resource requests an input receives. The independent `*_batch_size` and `*_batch_max_size` parameters control how many inputs share a task and which inputs may join a batch. To change CPU, memory, or time requests within a class, override the resource labels from `conf/base.config` in your custom config.

Workload size is stored as per-sample channel metadata rather than re-read by every downstream database. DRAM measures the final decompressed/renamed input FASTA once for CALL_GENES, TRNA_SCAN, and RRNA_SCAN. After gene calling, it separately measures the called protein FASTA for every HMM/MMseqs search and the filtered FASTA for consumers such as QUAST and antiSMASH. Files, collections, and directory contents within one input are summed recursively. Auxiliary description files and metadata tables are not included. HMM and MMseqs searches are also sized by their database; see [Search resources](#search-resources).

Each class's requests are in `conf/base.config`, under the labels listed in [Overriding labels and process resources](#overriding-labels-and-process-resources).

### Search resources

HMM_SEARCH and MMSEQS_SEARCH requests come from both the input's class and the database. A database is *small* when what the search holds is under 4 GiB: an MMseqs database's `.idx` index when it has one, otherwise the whole database. Small databases (MEROPS, CAMPER, CANT-HYD, CARD, TCDB, viral, and the small HMM sets) search in seconds; KOfam, VOG, Pfam, KEGG, and UniRef are big.

The requests are set by `process_hmm_search` and `process_mmseqs_search` in `conf/base.config`. Small databases get few CPUs and a shorter time limit; big databases scale CPUs with the input class. HMM memory follows the input, because profiles are streamed. MMseqs memory follows the index (or database) size, plus an allowance per CPU and headroom. Time is a fixed base plus a per-input rate times `search_batch_size`.

MMseqs2 maps its whole index into memory, so the request follows the index: KEGG asks for about 206 GiB and UniRef about 411 GiB, so `--max_memory` has to be above that. MMseqs2 judges memory from the machine, not the job's limit, and with too little memory it stalls until the time limit instead of failing. So before searching, each MMseqs task checks its memory against the index and stops with an error naming the size if it is too small. Raise `--max_memory` above the index size, or point the database parameter at a copy of the database without its `.idx*` files: without an index, DRAM passes `--split-memory-limit` and MMseqs2 splits the search to fit, which is slower but needs far less memory (KEGG ran in 40 GB).

On a retry, search tasks grow only what ran out: memory doubles after exit code 137 (killed, usually out of memory), and time doubles after 140 or 143 (time limit). CPUs stay the same.

With `--job_array_size`, Nextflow evaluates an array job's own request without task inputs, so search arrays ask for the `--max_cpus`, `--max_memory`, and `--max_time` caps. Each task inside the array still sizes itself.

`--max_cpus`, `--max_memory` and `--max_time` cap a single task's request. These are upper limits only; raising them does not increase a process request. A cluster configuration can override label resources when larger or smaller defaults are required.

Set `--job_array_size` to enable job arrays for bucketed CALL_GENES, TRNA_SCAN, RRNA_SCAN, HMM_SEARCH, and MMSEQS_SEARCH tasks on an executor that supports arrays. Values `0` and `1` disable arrays; values of `2` or greater specify the maximum number of tasks per array. Do not enable this parameter with an unsupported executor. Gene calling, tRNA scanning, and rRNA scanning remain separate process families, so each can fail, retry, and receive site-specific overrides independently.

## Overriding labels and process resources

Resource labels group tasks under the policies in `conf/base.config`. Override their directives in a custom config rather than editing the pipeline or renaming labels. The input-sensitive labels are:

| Label | Processes affected |
| --- | --- |
| `process_call_genes` | Gene calling |
| `process_trna_scan` | tRNAscan-SE |
| `process_rrna_scan` | Barrnap |
| `process_quast` | QUAST |
| `process_hmm_search` | All HMM searches |
| `process_mmseqs_search` | CPU and GPU MMseqs searches |
| `process_gpu` | GPU tasks; also configures GPU/container access |
| `process_array` | Tasks eligible for `job_array_size` |

Generic labels (`process_tiny`, `process_single`, `process_small`, `process_medium`, `process_big`, `process_huge`) give other processes fixed first-attempt requests, set in `conf/base.config`.

The semantic search labels apply to searches in every size class. Overriding `process_medium` does not change a search's medium class; override `process_hmm_search` or `process_mmseqs_search` instead.

For example, save this as `resources.config` to set fixed requests for all MMseqs searches and larger requests for KEGG in the large CPU search class:

```groovy
params {
    max_cpus = 32
    max_memory = '256.GB'
    max_time = '72.h'
}

process {
    withLabel: 'process_mmseqs_search' {
        cpus = 8
        memory = '64.GB'
        time = '12.h'
    }

    // Every database of a tool runs in the same processes, so pick one by its name.
    // These closures set the request for every database in this size class, not only KEGG.
    withName: '.*:MMSEQS_SEARCH_WORKFLOW:SEARCH_LARGE' {
        cpus   = { delegate.get('db_name') == 'kegg' ? 32 : 8 }
        memory = { delegate.get('db_name') == 'kegg' ? 256.GB : 64.GB }
        time   = { delegate.get('db_name') == 'kegg' ? 48.h : 12.h }
    }
}
```

The database names are those in `--anno_dbs` (CANT-HYD's MMseqs2 database is `cant_hyd`); `db_label` names the columns instead (`camper_mmseqs`, `camper_hmm`, ...). Use `delegate.get(...)`: in a job array's own request, task inputs are absent and it returns null.

With `--job_array_size` above 1, one array can hold tasks for several databases, and its scheduler settings (such as `queue` and `clusterOptions`) are set once for the whole array, without task inputs. So with job arrays, a single database can't be sent to its own queue; without them (the default) a `queue` closure like the ones above works per task.

Load it after your site settings with `-c cluster.config,databases.config,resources.config`. Check that your parameters file or explicit `--max_*` arguments do not lower these caps. `max_memory`, `max_cpus`, and `max_time` cap each task; they do not limit total workflow usage. `--threads` is not a replacement for process CPU directives.

To retain size-based CPU/memory requests while changing only search wall time, use a dynamic directive:

```groovy
process {
    withLabel: 'process_mmseqs_search' {
        time = { (1.h + (resource_class == 'small' ? 2.h : resource_class == 'medium' ? 4.h : 48.h) * params.search_batch_size) * task.attempt }
        // In a job array's own request task inputs are absent; read them with delegate.get('target') if you use them.
    }
}
```

Fixed overrides replace the default expressions, including their retry scaling and batching multipliers. The dynamic example preserves both for wall time. Most defaults scale resources with `task.attempt` on retries, subject to the same caps; the search labels instead grow only the resource that ran out ([Search resources](#search-resources)). Retries occur only when the error strategy allows them. Set requests to values supported by the chosen partition.

For selector priority, `withName` overrides `withLabel`, which overrides unselected `process` defaults. An included process alias takes priority over its original name, and a fully qualified selector takes priority over either. A plain `process.memory` override therefore may not affect labeled DRAM tasks. See [Nextflow process selectors](https://www.nextflow.io/docs/stable/config.html#process-selectors).

All databases of a tool run through one workflow, split by genome size class. Useful selectors include:

| Selector | Scope |
| --- | --- |
| `withName: MMSEQS_SEARCH` | All CPU MMseqs searches |
| `withName: MMSEQS_SEARCH_GPU` | All GPU MMseqs searches |
| `withName: HMM_SEARCH` | All HMM searches |
| `withName: '.*:MMSEQS_SEARCH_WORKFLOW:SEARCH_LARGE'` | Large CPU MMseqs tasks |
| `withName: '.*:HMM_SEARCH_WORKFLOW:SEARCH_LARGE'` | Large HMM tasks |
| `withName: '.*:MMSEQS_SEARCH_GPU_WORKFLOW:SEARCH_GPU_.*'` | All GPU MMseqs size classes |

To narrow any of these to one database, use a closure on `db_name` (MMseqs2) or `db_label` (HMM) as in the example above.

Replace older per-database selectors (`.*:MMSEQS_KEGG:SEARCH_.*`, `MMSEQS_SEARCH_KEGG_.*`, `HMM_SEARCH_KOFAM_.*`) with these patterns and a closure. Each task's tag in `.nextflow.log` or the execution trace starts with its database's label. Keep initial scheduler directives uniform within each array-capable process when using job arrays.

Inspect merged config before launching, using your local checkout or the cached pipeline directory containing the revision you pulled:

```bash
nextflow -c cluster.config,databases.config,resources.config config /path/to/DRAM \
    -profile apptainer,slurm -flat
```

This checks config loading but does not validate every selector against running tasks or apply a run's `-params-file`. Check actual CPU/memory/time requests in the execution trace and the task's `work/.../.command.run` submission script after a small run.

## Tool options

`ext.args` in your own config passes options to the tool a process runs. Where `conf/modules.config` sets `ext.args` for a process, yours replaces it, so repeat any of those flags you want to keep.

| Selector | Tool | Notes |
| --- | --- | --- |
| `withName: MMSEQS_SEARCH` | `mmseqs search` | See [sensitivity rounds](#optional-mmseqs2-sensitivity-rounds) for `-s` |
| `withName: MMSEQS_SEARCH_GPU` | `mmseqs search --gpu 1` | Every database |
| `withName: HMM_SEARCH` | `hmm_search.py` | DRAM's HMMER wrapper; see [stricter HMMER filters](#optional-stricter-hmmer-filters) |
| `withName: RRNA_SCAN` | barrnap | Has a default in `conf/modules.config` |
| `withName: TRNA_SCAN` | tRNAscan-SE | Has a default in `conf/modules.config` |
| `withName: QUAST` | `quast.py` | |
| `withName: CALL_GENES` | The `--gene_caller` | |

A closure narrows a search's options to one database, as in [Per-database cut-offs](#per-database-cut-offs). For example, a run of archaeal genomes, with MMseqs2 asked for more hits per gene for UniRef:

```groovy
process {
    withName: RRNA_SCAN {
        ext.args = '--kingdom arc'
    }
    withName: TRNA_SCAN {
        ext.args = '-A'
    }
    withName: 'MMSEQS_SEARCH|MMSEQS_SEARCH_GPU' {
        ext.args = { db_name == 'uniref' ? '--max-seqs 500' : '' }
    }
}
```

A tool stops the run when it rejects an option, with its own message in the error. tRNAscan-SE is the exception: it warns about an option it doesn't know and carries on without it, so check its log if tRNA counts look wrong.

## Gene-calling and RNA batching

`--call_batch_size` runs the Gene Caller sequentially for up to that many input FASTAs in one CALL_GENES task. `--rna_batch_size` similarly groups FASTAs per task, but tRNAscan-SE and Barrnap still run in separate tasks. Set either to `1` for one task per input, which streams inputs as they become ready.

`--call_batch_max_size` and `--rna_batch_max_size` set the largest individual FASTA allowed to join the corresponding batch. An input above its limit runs alone. Inputs at or below the limit may be grouped up to the configured batch size even when their combined size exceeds the limit. A batch's resource class is the class of its largest member.

Small runs get smaller batches so their tasks can run side by side: a run makes at least as many batches as the batch size, until that means one input per batch, and splits inputs evenly. With a batch size of 10, 1–10 inputs run one per task, 15 inputs run in 8 tasks of 1–2, and 100 or more run in batches of 10.

When either batch size is greater than one, that stage waits for all its inputs and sorts them by sample name to produce deterministic batches. Wall time is a fixed base plus a per-input rate times the configured batch size (see `conf/base.config`), then limited by `max_time`; CPU and memory are not multiplied. Outputs are restored to the existing per-sample channels and filenames.

## Search batching

`--search_batch_size` puts up to that many inputs against one database in a single task. `1` runs one task per input per database and streams inputs as they become ready. As with gene calling, small runs get smaller batches (see [Gene-calling and RNA batching](#gene-calling-and-rna-batching)). HMM searches run one after another inside the task. MMseqs searches run once for the whole batch: the inputs' proteins form one query database, so the target database is loaded once, and hits are split back to each input. MMseqs E-values depend only on the target database, so each input gets the same hits it would alone. Every input keeps its own gene locations and output filenames.

`--search_batch_max_size` is the largest individual query input allowed to join a batch. Inputs at or below the limit can be grouped up to `search_batch_size`, regardless of their combined size. An input above the limit runs alone. Database size is never considered. These options affect HMM and MMseqs searches only.

When batching is enabled, each database workflow waits for its input channel to finish and sorts by sample name before packing. This makes batch membership independent of task completion order, at the cost of delaying searches until all queries are ready. A batch's resource class comes from its largest individual protein query, whose size was measured once before database fan-out. The combined size of the batch, database size, and generated MMseqs index size do not affect its class; the database sets the rest of the request (see [Search resources](#search-resources)).

CPU and memory follow [Search resources](#search-resources). Search wall time grows with the configured `search_batch_size` (one fixed hour plus a per-input rate), then is capped by `max_time`. Even partial batches use that same multiplier so every array-capable process has uniform initial requests. Choose a smaller batch size or override the search resource labels if the resulting time cap is insufficient. Site overrides must also keep initial scheduler directives uniform within each array-capable process.

Batching and arrays can be used independently or together:

```bash
nextflow run BortonWrightonLabs/DRAM -r dev \
    -profile apptainer,slurm -c cluster.config \
    --search_batch_size 10 --search_batch_max_size '1.GB' \
    --job_array_size 100 [OPTIONS]
```

Here each array contains up to 100 tasks, and each task searches up to ten inputs. Arrays still contain independently scheduled tasks; batching reduces the number of tasks themselves.

For every batching option, Nextflow caches and retries an entire batch task. A failed member fails the task, and retrying it repeats the other members too; retries occur only when the configured error strategy permits them. Changing the input set or batching parameters can change membership and reduce cache reuse. Per-sample output channels and published filenames are preserved. Larger batches cut per-task scheduler overhead but run fewer tasks in parallel, which slows small runs.

## Optional MMseqs2 sensitivity rounds

`--mmseqs_sensitivity_rounds_dbs kegg` searches the listed MMseqs databases in rising sensitivity rounds (`--start-sens 1 --sens-steps 3 -s 5.7`). MMseqs2 first searches every gene at low sensitivity, then sends only the genes still without a hit to the next, more sensitive round, ending at the default `-s 5.7`. It's opt-in.

This is the approach the [MMseqs2 user guide](https://mmseqs.com/latest/userguide.pdf) recommends under "How to find the best hit the fastest way". The guide says it can speed up best-hit searches 4–10 times. It also says there's a small chance the best hit is missed, because hits found at low sensitivity share more highly conserved k-mers, and that a higher start sensitivity (`--start-sens 4`) reduces this effect. To try that, set `ext.sensitivity_rounds_args` (below).

The trade-off, measured on KEGG with 15 genomes (53,980 genes, one merged search):

- About 7–8× less CPU time (48,192 s → about 6,200 s) and about 6× less wall time.
- About 32 of 52,660 annotated genes (0.06%) change. 23 genes lost their hit, none of which had a KO; most were close to the 60-bit cutoff. Of the 9 genes whose KO changed, 3 lost their KO, 4 gained a KO from a weaker hit, and 2 swapped to a closely related KO.
- Rounds can only make a best hit weaker, never stronger: a gene that finds a passing hit in an early round never reaches the later rounds, where a better hit might be.

Rounds pay off on large databases such as KEGG and UniRef. On small databases they save little and can still swap in weaker hits. They apply to CPU searches only: a listed database that runs on GPU or a database not in `--anno_dbs` is skipped with a warning. An unknown name stops the run.

The flags come from `ext.sensitivity_rounds_args` on `MMSEQS_SEARCH` in `conf/modules.config`. To try other rounds, override it in your own config; the closure can read `db_name`, so the change can apply to one database (note that CANT-HYD's `db_name` is `cant_hyd`). The measured trade-off above applies only to the default flags.

```groovy
process {
    withName: MMSEQS_SEARCH {
        // KEGG starts at the higher sensitivity the MMseqs2 user guide suggests; the rest keep the default
        ext.sensitivity_rounds_args = { db_name == 'kegg' ? '--start-sens 4 --sens-steps 2 -s 5.7' : '--start-sens 1 --sens-steps 3 -s 5.7' }
    }
}
```

`ext.args` on `MMSEQS_SEARCH` adds any other options to the `mmseqs search` step, whether or not rounds are on. MMseqs2 rejects a flag given twice (`Duplicate parameter`), so change the rounds through `ext.sensitivity_rounds_args`, not by repeating `-s` in `ext.args`.

## Optional stricter HMMER filters

`--hmm_strict_filters_dbs kofam` searches the listed HMM databases with stricter HMMER filter thresholds (`--F1 0.002 --F2 1e-4`). It's opt-in.

HMMER passes each gene–profile pair through three filters before the full score (MSV, Viterbi, Forward), with P-value thresholds F1, F2 and F3 (defaults 0.02, 1e-3, 1e-5). Stricter thresholds send fewer pairs on to the slower stages. The filter scores are estimates, so now and then a real hit scores low early and is dropped.

The trade-off, measured on KOfam with 3 genomes (4,845 genes with a KO), 6 threads:

| Filters | CPU time saved | KOs lost | KOs gained | KOs changed |
|---|---|---|---|---|
| `--F1 0.005` | 10% | 4 | 0 | 1 |
| `--F1 0.002 --F2 1e-4` (the default for this option) | 20% | 6 | 0 | 1 |
| `--F1 0.001 --F2 1e-5 --F3 1e-6` | 26% | 7 | 0 | 1 |

KOfam is where this pays off: it takes most of the HMM search time. Pfam takes about 40% of KOfam's time, the other HMM databases (VOG, FeGenie, metals, sulfur, CAMPER, CANT-HYD, DRAM_DB) much less, and the trade-off wasn't measured on them. Metals keeps weaker hits (`--metals_e_value 1e-3`), which stricter filters are more likely to drop. dbCAN runs its own search and isn't affected. A listed database not in `--anno_dbs` is skipped with a warning. An unknown name stops the run.

The thresholds come from `ext.strict_filters_args` on `HMM_SEARCH` in `conf/modules.config`. To try others, override it in your own config; the closure can read `db_label`, the search's column prefix (note that CANT-HYD's is `cant_hyd_hmm`, CAMPER's `camper_hmm` and VOG's `vogdb`). The measured trade-off above applies only to the default thresholds.

```groovy
process {
    withName: HMM_SEARCH {
        // KOfam uses the strictest measured filters; the rest keep the default
        ext.strict_filters_args = { db_label == 'kofam' ? '--F1 0.001 --F2 1e-5 --F3 1e-6' : '--F1 0.002 --F2 1e-4' }
    }
}
```

## Your own Gene Caller

`--gene_caller custom` runs your own script in place of DRAM's Gene Caller. Set it in a config file:

```groovy
params.gene_caller = 'custom'
params.custom_gene_caller = [script: '/path/to/bakta_caller.py', files: ['/dbs/bakta'],
                             container: '<an image with bakta>']
```

The fields are a Hook's (see [Hooks](#hooks)), without `name`: `script`, and optionally `files`, `args`, and `container` or `conda`. Without `container` or `conda`, the script runs in DRAM's gene-calling environment, which has Python 3 and pyrodigal.

DRAM runs the script as `script IN OUT [files...] [args]` on a batch of genomes (`--call_batch_size`). `IN` holds each genome's contigs as `<genome>.fa`, after DRAM drops contigs shorter than `--min_contig_len`. For each, the script writes `OUT/<genome>.faa`, `OUT/<genome>.fna` and `OUT/<genome>.gff`, in Prodigal's formats; converting another tool's output is the script's job:

- Each gene is named `<contig>_<number>`, after a contig in `<genome>.fa`.
- Each `.faa` header is Prodigal's: the gene, its start, stop and strand (`1` or `-1`), and an `ID=` field ending in `_<number>`, separated by ` # `:
  ```
  >k121_3157_1 # 2 # 580 # -1 # ID=1_1;partial=10
  ```
- The `.fna` has a record for each `.faa` gene, and the `.gff` a line whose `ID=` is the gene.

The script may also write `OUT/extra_annotations.tsv`, such as the tool's own annotations: `query_id`, `input_fasta` (the genome) and any new columns. It may have rows for genes and for features the `.faa` doesn't have, such as tRNAs; those have no sequence and no search hits. With `--annotate`, DRAM merges it into `raw-annotations.tsv` by gene, before `after_combine` Hooks run. Its columns may not repeat a `raw-annotations.tsv` column, such as `contig`.

DRAM checks the files and stops the run, naming the Gene Caller, if one is missing or breaks these rules. It publishes them as DRAM's own (`<genome>_called_genes.*` in `ANNOTATE/PRODIGAL` and `ANNOTATE/RENAMED_GFFS`), and `after_call` Hooks run on them. The environment variable `DRAM_CPUS` holds the task's CPUs; set them, and memory and time, for `process_call_genes` in your config. [tests/custom_gene_caller](https://github.com/BortonWrightonLabs/DRAM/tree/dev/tests/custom_gene_caller) has a working example, run by the tests.

## Your own databases

`--custom_mmseqs_dbs` and `--custom_hmm_dbs` search your own MMseqs2 and HMM databases alongside the built-in ones. Each takes comma-separated paths:

```bash
nextflow run WrightonLabCSU/DRAM --annotate \
    --custom_mmseqs_dbs /dbs/mydb.mmsdb,/dbs/otherdb.mmsdb \
    --custom_hmm_dbs /dbs/myhmms.hmm,/dbs/more_hmms/ [OPTIONS]
```

- **MMseqs2:** the path to the database's `.mmsdb` file, built with `mmseqs createdb` (and optionally `mmseqs createindex`). Its other files (`mydb.mmsdb_h`, `mydb.mmsdb.index`, ...) must sit in the same folder. DRAM links that whole folder into the search.
- **HMM:** a `.hmm` file, or a folder of `.hmm` files.

Each database is named after its file or folder: `/dbs/mydb.mmsdb` gives `mydb_*` columns in `raw-annotations.tsv`, as does `/dbs/mydb.hmm` or folder `/dbs/mydb/`. To change the column names, rename the file. A name may only use lowercase letters, digits and `_`. The run stops if two custom databases share a name, or if one is named after a built-in database (`kegg`, `pfam`, `kofam`, ...).

Custom databases are searched whatever `--anno_dbs` says. Custom MMseqs2 searches use `--bit_score_threshold`, and custom HMM searches use `--custom_hmm_e_value`. Their names can also go in `--mmseqs_sensitivity_rounds_dbs`, `--mmseqs_gpu_exclude_dbs` and `--hmm_strict_filters_dbs`.

With `-profile gpu`, custom MMseqs2 databases run on GPU like the built-in ones, so each must be GPU-ready: built with `mmseqs createdb <target.faa> mydb.mmsdb --gpu 1` and indexed with `mmseqs createindex mydb.mmsdb <tmp> --index-subset 2`. To search one on CPU instead, list it in `--mmseqs_gpu_exclude_dbs`.

### Descriptions

To add descriptions, put a TSV named `<name>_descriptions.tsv` next to the database: `mydb_descriptions.tsv` beside `mydb.mmsdb` or `mydb.hmm`, or inside folder `/dbs/mydb/`. Its first column holds the target IDs (MMseqs2) or profile names (HMM), and a `description` column holds the text:

```
id	description
P12345	nitrogenase iron protein
```

The descriptions go in the `<name>_description` column. For MMseqs2 databases, a target the file doesn't list (or lists with a blank description) gets its whole FASTA header instead, and with no file every target does. For HMM databases, it gets the profile's own description (its `DESC` line), or, for a profile without one, the description Summarize gives a Gene ID of the same name. Built-in HMM databases are described the same way. A wrongly named file is skipped, so the run's log says which file each custom database used, or `none`:

```
Custom MMseqs2 database mydb: /dbs/mydb.mmsdb; descriptions: /dbs/mydb_descriptions.tsv
```

### Extra columns

Any other column in the file, such as a class or category, goes in `raw-annotations.tsv` as `<name>_<column>`. Rules can match on it like any other annotation column. The columns that hold cut-offs (`A_rank` and `B_rank`, and for HMM databases `threshold` and `score_type`) are used by the search and not published. Nor is a column that would take the name of one the search writes, such as `ids` or `full_bitScore`.

Built-in HMM databases don't publish the extra columns of their own sheets. To turn them on for one, or off for a custom HMM database, set `ext.extra_columns` on `HMM_SEARCH`. The closure reads `db_label`; returning `null` keeps the default. This adds VOG's `vogdb_FunctionalCategory`, among others:

```groovy
process {
    withName: HMM_SEARCH {
        ext.extra_columns = { db_label == 'vogdb' ? true : null }
    }
}
```

### Ranks

For an MMseqs2 database, `A_rank` and `B_rank` columns in the same file give each target its own bit score cut-offs. A hit below its target's `B_rank` (or `A_rank`, when `B_rank` is blank) is dropped, and the others get `A` or `B` in `<name>_rank`. A target the file doesn't list keeps its hits, without a rank.

### Per-database cut-offs

To give one database its own cut-off, set `ext.bit_score_threshold` on `MMSEQS_SEARCH` (and `MMSEQS_SEARCH_GPU` with `-profile gpu`), or `ext.e_value` on `HMM_SEARCH`, in your own config. The closure reads `db_name` (MMseqs2) or `db_label` (HMM). Returning `null` keeps the option's cut-off. This works for built-in databases too, except Pfam: each Pfam family's own gathering cut-off decides its hits.

```groovy
process {
    withName: 'MMSEQS_SEARCH|MMSEQS_SEARCH_GPU' {
        ext.bit_score_threshold = { db_name == 'mydb' ? 100 : null }
    }
    withName: HMM_SEARCH {
        ext.e_value = { db_label == 'myhmms' ? 1e-10 : null }
    }
}
```

Profiles that carry their own gathering cut-offs (GA lines, as in Pfam, TIGRFAM or NCBIfam) can use them instead of an E-value: set `ext.cut_ga` on `HMM_SEARCH` to a closure that is true for those databases. Pfam always uses them. Such a database keeps every hit that passes its profile's cut-off, with no coverage filter, and names hits by the profile's accession (`TIGR00001.1`) rather than its name, so a descriptions sheet next to it is keyed by accession. Every profile of the database needs a GA line, or the search stops naming the first one without.

```groovy
process {
    withName: HMM_SEARCH {
        ext.cut_ga = { db_label == 'myhmms' }
    }
}
```

`ext.args` on `HMM_SEARCH` adds other options to its `hmm_search.py` command.

## Your own search tools

A Custom Search runs your own search tool (DIAMOND, BLAST, eggNOG-mapper, ...) on the called genes, next to the built-in searches. Set Custom Searches in a config file:

```groovy
params.custom_searches = [
    [name: 'diamond_nr', script: '/path/to/diamond_search.sh',
     files: ['/dbs/nr.dmnd'], args: '--sensitive', container: '<an image with diamond>'],
]
```

The fields are a Hook's (see [Hooks](#hooks)): `name`, `script`, and optionally `files` (the tool's database, say), `args`, and `container` or `conda`. DRAM runs the script as `script IN OUT [files...] [args]` on a batch of genomes, batched like the built-in searches (`--search_batch_size`). `IN` holds each genome's `.faa`; for each, the script writes `OUT/<the .faa's name without .faa>.tsv`, a TSV with:

- `query_id`: the gene, as named in the `.faa`.
- `<name>_id`: the hit, such as `diamond_nr_id`.
- Any other columns, each named `<name>_*` (`diamond_nr_bitScore`, ...), so they can't overwrite another search's.

A gene with no hit gets no row. DRAM checks each file and stops the run, naming the search, if one is missing, lacks those columns, or hits a gene the `.faa` doesn't have. The environment variable `DRAM_CPUS` holds the task's CPUs; set them, and memory and time, for `withName: CUSTOM_SEARCH` in your config.

A Custom Search runs whatever `--anno_dbs` says. Its name follows the custom database rules: lowercase letters, digits and `_`, not shared with another Custom Search or any built-in or custom database. `after_search` Hooks can name it in `databases`. [tests/custom_searches](https://github.com/BortonWrightonLabs/DRAM/tree/dev/tests/custom_searches) has a working example, run by the tests.

## Hooks

A Hook is your own script that DRAM runs at a Hook Point: it gets the files DRAM has there, gives them back changed or extended, and DRAM carries on with them. The Hook Points are:

| Hook Point | Runs | `IN` holds |
| --- | --- | --- |
| `after_call` | After gene calling, or on `--input_genes`, before anything reads the genes; once per genome | The genome's `.faa`, and its `.fna` and `.gff` when DRAM has them, under their names (`<genome>_called_genes.faa` from gene calling) |
| `after_search` | After an MMseqs2, HMM or [Custom Search](#your-own-search-tools) (not dbCAN or RGI, which run their own tools), before its hits are combined; once per database the Hook names | That database's hits, one CSV per genome, named `<genome>___...csv` |
| `after_combine` | Just before Refine, with `--annotate` or `--annotations` | `raw-annotations.tsv` |
| `after_refine` | After Refine; needs `--summarize`, `--visualize`, `--traits` or `--refine` | Refine's folders as it publishes them (`SUMMARIZE/`, `VISUALIZE/`, `TRAITS/`), tables and HTML |

Set Hooks in a config file, as a map of Hook Point to a list of Hooks:

```groovy
params.hooks = [
    after_combine: [
        [name: 'amg_flags', script: '/path/to/amg_flags.py',
         files: ['/path/to/affi-contigs.tab'], args: '--min-score 2'],
        [name: 'lab_flags', script: '/path/to/lab_flags.R', container: 'rocker/tidyverse:4.4'],
    ],
    after_search: [
        [name: 'min_score', script: '/path/to/min_bitscore.py', databases: ['kofam', 'vog'], args: '--min 100'],
    ],
]
```

| Field | Meaning |
| --- | --- |
| `name` | Lowercase letters, digits and `_`; names the task and its errors |
| `script` | The script; it must start with a `#!` line |
| `files` | Optional: other files the script needs |
| `args` | Optional: options for the script, as one string |
| `container` or `conda` | Optional: where the script's software comes from |
| `needs` | `after_combine` and `after_refine` only: other files of the run the Hook needs, e.g. `['fastas', 'rnas']` (below) |
| `databases` | `after_search` only: the databases whose hits the Hook changes, by `--anno_dbs` name (`camper` is both its searches) or column prefix (`camper_hmm`). Each must be searched in the run |

A Hook's `needs` are linked into folders next to `IN`, in the formats DRAM publishes them:

```{csv-table}
:file: ../assets/hook_needs.tsv
:delim: tab
:header-rows: 1
```

A Hook that needs what the run lacks stops the run before it starts. Needs are only ever files DRAM publishes anyway, never its intermediate files, which may change between releases. For contig lengths alone, `raw-annotations.tsv` already has `scaffold_length`.

DRAM runs a Hook as `script IN OUT [files...] [args]`. `IN` is a folder of the Hook Point's files; the script writes its version of each to the empty folder `OUT`, under the same name (at `after_refine`, under the same folder). Hooks at one Hook Point run in the order listed, each getting the last one's output, so Hooks from different sources stack; DRAM runs at most 5 at one Hook Point. For more, combine some into one script whose container has all their dependencies.

DRAM checks each Hook's output before using it, and stops the run, naming the Hook, if the output breaks these rules:

- A Hook may add columns, change values and drop rows.
- `after_call`: it must give back every file and add no genes. It may drop genes, but a gene in two of the files must stay in both or leave both. DRAM reads gene positions from the `.faa` headers, so keep them as the Gene Caller wrote them.
- `after_search`: it must give back every file, keep `query_id`, and add no hits for genes the search didn't hit. The genome is in the file name.
- `after_combine`: it may not drop `query_id` or `input_fasta`, change a gene's `input_fasta`, or add genes DRAM doesn't have. A gene is its `query_id` and `input_fasta`: two genomes may have a gene of the same name. To add genes, or columns for some genes, write them to `OUT/extra_annotations.tsv` too: `query_id`, `input_fasta` and the new columns. DRAM merges it into `raw-annotations.tsv` by gene. `raw-annotations.tsv` already has `contig`, so a Hook that wrote its own contig column should use DRAM's.
- `after_refine`: it must give back every file under its folder. DRAM doesn't read them, so their contents are the Hook's to change. Put new tables in `OUT/extras/`.

Without `container` or `conda`, a Hook runs in an environment that has Python 3 with `pandas`, `polars`, `click` and `dram_rules`; DRAM promises nothing else in it. `dram_rules` is the copy Refine runs, so a Hook can read and match Gene IDs as rules do: see [Reading Gene IDs Outside a Rule](https://github.com/BortonWrightonLabs/dram-rules/blob/main/docs/custom_rule_functions.md#reading-gene-ids-outside-a-rule). A Hook needs no Python if it names its own container.

Each Hook and each check is a small task of its own, so editing a Hook reruns only the Hook. To keep them off your cluster's queue, run them where Nextflow runs:

```groovy
process {
    withName: 'HOOK|CHECK_HOOK' {
        executor = 'local'
    }
}
```

The published files are the last Hook's checked output: the called genes in `ANNOTATE/PRODIGAL` and `ANNOTATE/RENAMED_GFFS` (`after_call`), `ANNOTATE/raw-annotations.tsv` (`after_combine`), and Refine's folders (`after_refine`). `after_search` Hooks' hits are published only as part of `raw-annotations.tsv`.

A Hook may also write files of its own, such as a table or a plot, anywhere under `OUT/extras/`. DRAM publishes them under `HOOKS/<Hook Point>/<Hook name>/`, in a folder per genome at `after_call` and per database at `after_search`, once the Hook's other files pass their checks. DRAM never reads them: the next Hook gets the Hook Point's files, not another Hook's extras. To add annotation columns, use `extra_annotations.tsv` instead.

The Hooks in [tests/hooks](https://github.com/BortonWrightonLabs/DRAM/tree/dev/tests/hooks) are working examples, run by the tests.

## Extensions

An Extension adds one capability to DRAM, such as viral annotation, without a fork: a config file with the Hooks, databases, rule sheets and rule functions it points to, kept in its own repository. It is run with DRAM's own command and its config:

```bash
nextflow run BortonWrightonLabs/DRAM -r <release> -c /path/to/extension/ext.config \
    --ext_dir /path/to/extension --input_fasta fastas/ --outdir out/ --annotate
```

A config can set anything a user can: DRAM's options (`params.gene_caller`, `params.anno_dbs`, [your own databases](#your-own-databases), `params.viz_custom` and the other custom sheets, `params.functions`, `params.fasta_column`), [process settings](#overriding-labels-and-process-resources) such as `ext.args` or `ext.extra_columns`, and [Hooks](#hooks). A few things the config has to do for itself:

- **Find its own folder.** Nextflow gives a config file no way to find its folder (`projectDir` is DRAM's, `launchDir` is where the run started), so take the folder as an option, build the Extension's paths from it, and stop without it:

  ```groovy
  params.ext_dir = null
  if (!params.ext_dir) {
      error("ext.config needs --ext_dir (this Extension's folder).")
  }
  params.viz_custom = "${params.ext_dir}/data/my_sheet.tsv"
  params.hooks = [
      after_combine: [[name: 'my_flags', script: "${params.ext_dir}/bin/my_flags.py",
                       files: ["${params.ext_dir}/data"]]],
  ]
  ```

- **Declare its own options.** DRAM warns about options its schema doesn't know. Give each of the Extension's options a value in the config and list them in `validation.ignoreParams = ['ext_dir']`; that adds to DRAM's own list rather than replacing it.
- **Pin DRAM.** `-r` runs one DRAM release, so the Extension's README can say which it was tested with. Hooks only get files DRAM publishes, which are its interface; DRAM's intermediate files may change between releases.

A Hook can read and match Gene IDs as Refine does with `dram_rules`, in the environment Hooks run in (see [Hooks](#hooks)). For tables per contig rather than per genome, `params.fasta_column = 'contig'` reports Refine by DRAM's `contig` column.

Two Extensions run together with one `-c` each. Their `params.hooks` merge by Hook Point, but a later config's list for a Hook Point replaces an earlier one's: to run two Extensions' Hooks at one Hook Point, list them together in a config of your own.

For a worked example, see [dram2-viral-extension](https://github.com/BortonWrightonLabs/dram2-viral-extension): DRAM-v's AMG flags and scores as one `after_combine` Hook, with an AMG heatmap drawn by Refine. It is a showcase, not maintained by the DRAM team.

## Important Core Nextflow Options

Nextflow provides many command-line options to control how the pipeline is run. Below are some of the most important ones for DRAM2 users. You will also notice that all Nextflow options can be seen by running:

`nextflow run -help`

It is also worth noting that all Nextflow options are specified with a single dash `-`, while all DRAM2-specific options are specified with a double dash `--`.

`-bg`

Run the Nextflow driver in the background. Use it only where cluster policy permits persistent background processes; see [launching directly or in the background](#launching-directly-or-in-the-background).

`-profile`

This is the Nextflow profile to use. The profile determines how software dependencies are handled and what compute environment settings are used. Common profiles include `singularity`, `apptainer`, `docker`, `conda`, and `slurm`. Profiles can be composed as a comma-separated list.

The `full_mode` profile enables annotate, QC, refine (summarize, traits, visualize), and `anno_dbs = 'default'`. It does not enable rename. Runtime and executor profiles can be combined with it; choose one runtime. See `nextflow.config` for all built-in profiles. With the default config parser, profiles are applied in their definition order, not their order in the comma-separated list.

`-resume`

Reuse successfully completed tasks whose inputs, scripts, and relevant settings still match. Preserve both the launch directory's `.nextflow/cache` and the work directory selected with `-work-dir` (default `work/`). Resume from the same launch directory, using the same work directory and pipeline revision where possible. `-resume` resumes the latest run; `-resume <run_name_or_session_id>` selects a specific run. Changed inputs or settings can cause tasks to rerun; output files alone are insufficient to resume.

`-with-trace`

Write task execution details. DRAM already enables trace, report, timeline, and DAG outputs under `<outdir>/pipeline_info/`. Use `.nextflow.log` in the launch directory for driver and submission errors, and task `.command.err`, `.command.out`, and `.command.run` files in the work directory for task failures.


## Pipeline steps

`--rename`

Prefix assembly or protein FASTA headers with the sample filename to make identifiers unique across samples. This is optional. A FASTA whose headers all already start with `<filename>_` is passed through unchanged instead of being prefixed twice; one where only some do is renamed in full, with a warning in the task's `.command.err`.

`--call`

Call genes without requiring annotation. Gene calling is also enabled automatically when `--annotate` is combined with `--input_fasta`.

`--gene_caller` picks the Gene Caller; one runs for the whole run, and `--prodigal_mode` and `--prodigal_trans_table` apply to each built-in one:

- `prodigal`: Prodigal itself.
- `pyrodigal`: a reimplementation of Prodigal. On a 10 Mb Bradyrhizobium genome it called the same genes as Prodigal 2.5 times faster, in both modes. Raise the CPUs of `process_call_genes` and it uses them, one contig per thread.
- `pyrodigal_gv`: pyrodigal plus gene models for giant viruses and phages that use alternative genetic codes. On that Bradyrhizobium genome it too called the same genes as Prodigal, so it suits runs that mix viral and bacterial contigs.
- `custom`: your own Gene Caller, such as a wrapper around Bakta; see [Your own Gene Caller](#your-own-gene-caller). `--prodigal_mode` and `--prodigal_trans_table` don't reach it.

`--annotate`

Annotate called genes against the databases in `--anno_dbs [OPTIONS]` or `--use_[DB]`. With neither, and no custom database, it searches `--anno_dbs default`. See the Parameters API documentation for more details, or `--help`.

`--qc`

Run quality control options for the DRAM workflow. With `--input_fasta`, QC scans for rRNA and tRNA using Barrnap and tRNAscan-SE. Without raw FASTA, QC can collect precomputed `--rrnas` and `--trnas` tables. It can also add `--bin_quality` and `--taxa` data to annotations produced by `--annotate` or supplied with `--annotations`. QC outputs remain under the `ANNOTATE` output directory.

`--summarize`, `--visualize`, `--traits`, `--refine`

The Refinements, run together as one [dram-rules](https://github.com/BortonWrightonLabs/dram-rules) command on the annotations from this run or from `--annotations`. Each has its own flag; `--refine` runs all three.

- `--summarize` counts, per genome, the genes matching each rule of the Summarize Sheets and writes `SUMMARIZE/{topic,ecosystem,custom,custom_derived}_summary.{xlsx,tsv}`. Ecosystem summaries are built each run from the ecosystem visualize sheets: one row per Gene ID their rules look up, with the `rule`, `module` and `group` using it. `--viz_custom` sheets get one in `custom_derived_summary`.
- `--visualize` writes heatmaps of each rule's Presence or Coverage to `VISUALIZE/<sheet>/`, and their tables to `SUMMARIZE/<sheet>/`.
- `--traits` does the same for the built-in traits sheet, in `VISUALIZE/TRAITS/` and `SUMMARIZE/TRAITS/`.

Sheets: `--ecos` picks built-in ecosystem sheets (`ag`, `aquatic`, `bgc`, `eng_sys`, `gut`, or `none`) for both visualize and summarize. `--topics` picks topic Summarize Sheets (`assim`, `cell`, `energy`, `env`, `default` for all four, or `none`). `--sum_custom`, `--viz_custom` and `--traits_custom` add your own sheets, comma separated. Each Summary Collection workbook has one worksheet per sheet, named after the `--topics` or `--ecos` name, or the custom file's name without its extension, so with `--summarize` those `--sum_custom` and `--viz_custom` names must be valid Excel worksheet names, unique regardless of case, or Refine stops with a usage error before running; the `.tsv` names the worksheet in a `sheet` column. With `--traits`, a `--viz_custom` file named `TRAITS` is a usage error too, since its folder would be the traits folder. A custom sheet's tables and heatmaps keep its label column as the sheet names it (such as `label` or `gene_id`). `--descriptions` adds Description Tables (`gene_id`, `description`) for the Gene IDs in those derived summaries. `--functions` adds Python files of your own rule functions, comma separated, which the rules in your custom sheets can call; see dram-rules' [docs/custom_rule_functions.md](https://github.com/BortonWrightonLabs/dram-rules/blob/main/docs/custom_rule_functions.md) for how to write them. The same files can hold ID parsers (`@id_parser`), which tell every sheet how to read the Gene IDs in a column dram-rules doesn't know, such as a custom database's. `--mapping` adds per-sample abundances to visualize and traits; with `--annotate` they are also added to `raw-annotations.tsv` as `sample:<name>` columns (Sample Columns), after every other column, which dram-rules reads in place of a mapping file. tRNAs from `--qc` count as genes in every Refinement. A rule that reads an annotation column the annotations lack, such as `taxonomy` without `--taxa`, is left out of the results, with a warning in the Refine task's `.command.err`; a misspelled column name in a custom sheet leaves its rule out the same way.

The tables report per genome; `--fasta_column` names another annotations column to report per instead, such as `contig` for per-contig tables. Its values must be unique across genomes: `scaffold` from `--annotate` drops the genome's name, so two genomes can share a scaffold name and would be counted together, while `contig` keeps it. Refine then leaves out tRNAs, which DRAM counts per genome. A column the annotations don't have stops the run.

In an annotations column dram-rules doesn't know, such as one a Hook wrote, a cell is one Gene ID. If its cells hold several, name the separator with dram-rules' `--split_column`, through `ext.args` on `REFINE` in a config file:

```groovy
process {
    withName: REFINE {
        ext.args = "--split_column my_id=';'"
    }
}
```

For anything a separator can't describe, put an `@id_parser` for the column in a `--functions` file instead.

`--sum_ecos`, `--sum_topics`, `--viz_rules_system`, `--viz_rules_tsv`, `--viz_mapping_file`, `--trait_rules_tsv`, `--product`, `--adjectives` and `--distill_*` still work but are deprecated.

## Other Command-Line Options Notes

Other command-line options exist to control specific parameters of the DRAM2 pipeline. These are all described in the [Parameters API](params_doc.md) documentation page, or can be seen by running:

`nextflow run BortonWrightonLabs/DRAM -r dev --help`

---

## DRAM2 example commands

Annotate pre-called proteins with KOfam:

```bash
nextflow run BortonWrightonLabs/DRAM -r dev \
    --input_genes /shared/project/proteins --outdir /shared/project/protein-results \
    --rename --annotate --anno_dbs kofam \
    -profile apptainer -c databases.config
```

Summarize existing DRAM annotations without rerunning annotation:

```bash
nextflow run BortonWrightonLabs/DRAM -r dev \
    --annotations /shared/project/annotations.tsv --outdir /shared/project/summary-results \
    --refine --ecos 'eng_sys,ag' \
    -profile apptainer
```

Run all databases found at their configured paths on SLURM, including traits, and reuse eligible completed tasks:

```bash
nextflow run BortonWrightonLabs/DRAM -r dev \
    --input_fasta /shared/project/genomes --outdir /shared/project/dram-results \
    --rename --annotate --anno_dbs all --qc --refine \
    --ecos 'eng_sys,ag' \
    -profile apptainer,slurm -c cluster.config,databases.config \
    -work-dir /shared/project/dram-work -resume
```

The same steps through `full_mode`:

```bash
nextflow run BortonWrightonLabs/DRAM -r dev \
    --input_fasta /shared/project/genomes --outdir /shared/project/dram-results \
    --rename --ecos 'eng_sys,ag' \
    -profile apptainer,slurm,full_mode -c cluster.config,databases.config \
    -work-dir /shared/project/dram-work -resume
```

Reuse saved run parameters and override resources:

```bash
nextflow run BortonWrightonLabs/DRAM -r dev \
    -profile apptainer,slurm \
    -c cluster.config,databases.config,resources.config -params-file run.yml \
    -work-dir /shared/project/dram-work -resume
```
