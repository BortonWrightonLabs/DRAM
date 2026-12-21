#!/usr/bin/env python
"""Check a user script's output against its contract; write what passes to RESULT.

    check_hook.py MODE NAME IN OUT RESULT

MODE is a Hook Point, or one of the steps a user's script replaces. A Hook may add columns,
change values and drop rows. It may not drop the key columns or add genes DRAM doesn't have.

- after_call: IN holds one genome's called genes (.faa, and .fna and .gff when DRAM has them);
  each must come back under its name. A Hook may drop genes, but a gene in two of the files
  stays in both or leaves both.
- after_search: IN holds one database's formatted hits, one CSV per genome; each must come
  back under its name, keeping query_id (the genome is in the file name).
- after_combine: IN holds raw-annotations.tsv, keyed by query_id and the FASTA column: two
  genomes may share a query_id. New genes go in extra_annotations.tsv instead, merged here by both.
- after_refine: IN holds Refine's folders (SUMMARIZE/, VISUALIZE/, TRAITS/); every file in them
  must come back under its path. The check reads none of them.
- custom_search: IN holds a batch of genomes' .faa files; a Custom Search NAME writes
  OUT/<faa name without .faa>.tsv for each, with query_id, NAME_id and only NAME_* columns,
  hitting only the genome's genes. RESULT gets <genome>___NAME_hits.csv, which combine reads.
- gene_caller: IN holds a batch of genomes' contigs as <genome>.fa; a custom Gene Caller writes
  OUT/<genome>.faa, .fna and .gff, with Prodigal's .faa headers and genes named <contig>_<number>,
  and a .fna record and a GFF ID= for each .faa gene. RESULT gets <genome>_called_genes.*.
  It may also write extra_annotations.tsv (query_id, the FASTA column and any new columns, for
  any genes), which RESULT gets too.
- gene_caller_extra: IN holds raw-annotations.tsv, OUT the Gene Caller's checked
  extra_annotations.tsv files, one per batch; RESULT gets raw-annotations.tsv with them merged.

At a Hook Point, a Hook may also write anything under OUT/extras, which no check reads; DRAM
publishes it as the Hook's own (docs/usage.md, Hooks).

Each check returns (outputs, problems): outputs maps a RESULT file name to the file to copy or
the table to write, and is written only when there are no problems.
"""

import itertools
import os
import re
import shutil
import sys
from pathlib import Path

import click
import polars as pl

FASTA_COLUMN = os.getenv("FASTA_COLUMN", "input_fasta")
KEYS = ["query_id", FASTA_COLUMN]
EXTRA = "extra_annotations.tsv"
RAW = "raw-annotations.tsv"
# A Hook's own files, which DRAM publishes but never reads; CHECK_HOOK copies them out
EXTRAS = "extras"
# What parse_faa.sh and combine read from a .faa header: the gene <contig>_<number>, start, stop,
# strand, and Prodigal's ID=<anything>_<number>
PRODIGAL_HEADER = re.compile(r"\S+_\d+ # \d+ # \d+ # -?1 # ID=[^;\s]*_\d+(;|\s|$)")
GENE_FILES = (".faa", ".fna", ".gff")


def read(path):
    separator = "," if path.suffix == ".csv" else "\t"
    return pl.read_csv(path, separator=separator, infer_schema=False)


def listed(values, most=5):
    values = sorted(values)
    more = f" and {len(values) - most} more" if len(values) > most else ""
    return ", ".join(values[:most]) + more


def names_in(folder):
    return {p.name for p in folder.iterdir()}


def paths_in(folder):
    """Every file under folder, as a path relative to it, following links (IN links Refine's folders)."""
    return {
        str(Path(root, f).relative_to(folder))
        for root, _, files in os.walk(folder, followlinks=True)
        for f in files
    }


def file_problems(written, expected, hint):
    """The reasons the files written aren't exactly the ones expected."""
    problems = []
    if written - expected:
        problems.append(
            f"it wrote files DRAM doesn't read ({listed(written - expected)}); {hint}"
        )
    if expected - written:
        problems.append(f"it wrote no {listed(expected - written)}; {hint}")
    return problems


def lacks(table, columns, what):
    """The reason table lacks any of columns, if it does."""
    missing = [c for c in columns if c not in table.columns]
    return [f"its {what} has no {', '.join(missing)} column"] if missing else []


def gene_ids(path):
    """Gene IDs in a FASTA (first word of each header) or a GFF (each feature's ID=)."""
    if path.suffix in (".gff", ".gff3"):
        ids = (
            re.search(r"(?:^|;)\s*ID=([^;]+)", line.split("\t")[8])
            for line in path.read_text().splitlines()
            if line and not line.startswith("#") and line.count("\t") >= 8
        )
        return {m.group(1) for m in ids if m}
    return {
        line[1:].split()[0]
        for line in path.read_text().splitlines()
        if line.startswith(">") and line[1:].split()
    }


def changed_genes(before, after):
    """The query_ids of after's genes that before lacks: (new names, names before has in another genome).
    A gene is its query_id and genome, since two genomes may share a name (tests/gene_key)."""
    changed = set(
        after.select(KEYS).join(before.select(KEYS), on=KEYS, how="anti")["query_id"]
    )
    known = set(before["query_id"])
    return changed - known, changed & known


def merge_extra(annotations, extra):
    """raw-annotations.tsv outer-joined with extra_annotations.tsv on the key columns; the reasons it fails, if any."""
    problems = lacks(extra, KEYS, EXTRA)
    if problems:
        return None, problems
    shared = set(extra.columns) & set(annotations.columns) - set(KEYS)
    if shared:
        return None, [
            f"its {EXTRA} repeats columns of {RAW} ({listed(shared)}); change those in {RAW}"
        ]
    _, moved = changed_genes(annotations, extra)
    if moved:
        return None, [
            f"its {EXTRA} gives genes a different {FASTA_COLUMN} from {RAW} ({listed(moved)})"
        ]
    repeated = extra.filter(extra.select(KEYS).is_duplicated())["query_id"]
    if not repeated.is_empty():
        return None, [f"its {EXTRA} repeats genes ({listed(set(repeated))})"]
    return annotations.join(extra, on=KEYS, how="full", coalesce=True), []


def check_after_call(_name, in_dir, out_dir):
    names = names_in(in_dir)
    problems = file_problems(
        names_in(out_dir) - {EXTRAS},
        names,
        f"give back every file in IN; new genes go in {EXTRA} at after_combine",
    )
    if problems:
        return {}, problems
    before = {name: gene_ids(in_dir / name) for name in names}
    after = {name: gene_ids(out_dir / name) for name in names}
    for name in sorted(names):
        new = after[name] - before[name]
        if new:
            problems.append(f"its {name} has genes DRAM didn't call ({listed(new)})")
    for a, b in itertools.combinations(sorted(names), 2):
        uneven = (after[a] ^ after[b]) & before[a] & before[b]
        if uneven:
            problems.append(
                f"it kept genes in one of {a} and {b} but not the other ({listed(uneven)}); drop a gene from every file"
            )
    return {name: out_dir / name for name in names}, problems


def check_after_search(_name, in_dir, out_dir):
    names = names_in(in_dir)
    problems = file_problems(
        names_in(out_dir) - {EXTRAS},
        names,
        f"give back every file in IN; new genes go in {EXTRA} at after_combine",
    )
    for name in sorted(names & names_in(out_dir)):
        after = read(out_dir / name)
        if "query_id" not in after.columns:
            problems.append(
                f"its {name} has no query_id column; a Hook may not drop the key columns"
            )
            continue
        new = set(after["query_id"]) - set(read(in_dir / name)["query_id"])
        if new:
            problems.append(
                f"its {name} has hits for genes the search didn't hit ({listed(new)})"
            )
    return {name: out_dir / name for name in names}, problems


def check_after_combine(_name, in_dir, out_dir):
    if not (out_dir / RAW).exists():
        return {}, [
            f"it wrote no {RAW} in OUT (it wrote: {listed(names_in(out_dir)) or 'nothing'})"
        ]
    after = read(out_dir / RAW)
    problems = lacks(after, KEYS, RAW)
    if problems:
        return {}, [problems[0] + "; a Hook may not drop the key columns"]
    new, moved = changed_genes(read(in_dir / RAW), after)
    if new:
        problems.append(
            f"it added genes DRAM doesn't have ({listed(new)}); put new genes in {EXTRA}"
        )
    if moved:
        problems.append(f"it changed the {FASTA_COLUMN} of genes ({listed(moved)})")
    if after.select(KEYS).is_duplicated().any():
        problems.append(f"it repeated genes in {RAW}")
    if not problems and (out_dir / EXTRA).exists():
        after, problems = merge_extra(after, read(out_dir / EXTRA))
    return {RAW: after}, problems


def check_after_refine(_name, in_dir, out_dir):
    names = paths_in(in_dir)
    problems = file_problems(
        {p for p in paths_in(out_dir) if not p.startswith(f"{EXTRAS}/")},
        names,
        "give back every file in IN under its folder; write new files in OUT/extras",
    )
    return {name: out_dir / name for name in names}, problems


def check_custom_search(name, in_dir, out_dir):
    faas = {f"{p.stem}.tsv": p for p in in_dir.iterdir()}
    written = names_in(out_dir)
    problems = file_problems(
        written,
        set(faas),
        "write one <.faa name without .faa>.tsv per .faa in IN, and nothing else",
    )
    outputs = {}
    for tsv in sorted(set(faas) & written):
        hits = read(out_dir / tsv)
        missing = lacks(hits, ["query_id", f"{name}_id"], tsv)
        if missing:
            problems += missing
            continue
        stray = [
            c for c in hits.columns if c != "query_id" and not c.startswith(f"{name}_")
        ]
        if stray:
            problems.append(
                f"its {tsv} has columns not named {name}_* ({listed(stray)}), which could overwrite other searches' columns"
            )
        new = set(hits["query_id"]) - gene_ids(faas[tsv])
        if new:
            problems.append(
                f"its {tsv} has hits for genes not in {faas[tsv].name} ({listed(new)})"
            )
        # The genome, as combine reads it from the genes file's name
        outputs[f"{faas[tsv].stem.split('_called_genes')[0]}___{name}_hits.csv"] = hits
    return outputs, problems


def check_gene_caller(_name, in_dir, out_dir):
    genomes = {p.stem: p for p in in_dir.iterdir()}
    expected = {f"{g}{ext}" for g in genomes for ext in GENE_FILES}
    problems = file_problems(
        names_in(out_dir) - {EXTRA},
        expected,
        "write <genome>.faa, .fna and .gff for each <genome>.fa in IN, and nothing else",
    )
    outputs = {}
    if (out_dir / EXTRA).exists():
        extra = read(out_dir / EXTRA)
        missing = lacks(extra, KEYS, EXTRA)
        strays = set() if missing else set(extra[FASTA_COLUMN]) - set(genomes)
        problems += missing
        if strays:
            problems.append(
                f"its {EXTRA} has {FASTA_COLUMN} values not in IN ({listed(strays)}); use the genome, the .fa name without .fa"
            )
        outputs[EXTRA] = out_dir / EXTRA
    if problems:
        return {}, problems
    for genome in sorted(genomes):
        faa = out_dir / f"{genome}.faa"
        headers = [
            line[1:] for line in faa.read_text().splitlines() if line.startswith(">")
        ]
        bad = [h for h in headers if not PRODIGAL_HEADER.match(h)]
        if bad:
            problems.append(
                f"its {faa.name} has headers not in Prodigal's format ({listed(bad, most=2)}); "
                "write >GENE # START # STOP # STRAND # ID=..._N, like >k121_3_1 # 2 # 580 # -1 # ID=1_1;partial=10"
            )
        genes = gene_ids(faa)
        contigs = gene_ids(genomes[genome])
        strays = {g for g in genes if g.rsplit("_", 1)[0] not in contigs}
        if strays:
            problems.append(
                f"its {faa.name} has genes not named <contig>_<number> for a contig in {genome}.fa ({listed(strays)})"
            )
        for ext in GENE_FILES:
            if ext != ".faa":
                missing = genes - gene_ids(out_dir / f"{genome}{ext}")
                if missing:
                    problems.append(
                        f"its {genome}{ext} has no {'record' if ext == '.fna' else 'ID='} for genes in {faa.name} ({listed(missing)})"
                    )
            outputs[f"{genome}_called_genes{ext}"] = out_dir / f"{genome}{ext}"
    return outputs, problems


def check_gene_caller_extra(_name, in_dir, out_dir):
    annotations = read(in_dir / RAW)
    extras = [read(p) for p in sorted(out_dir.iterdir())]
    if not extras:
        return {RAW: annotations}, []
    merged, problems = merge_extra(annotations, pl.concat(extras, how="diagonal"))
    return {RAW: merged}, problems


# MODE: its check, and what a failure calls the script
CHECKS = {
    "after_call": (check_after_call, "Hook {name} (after_call)"),
    "after_search": (check_after_search, "Hook {name} (after_search)"),
    "after_combine": (check_after_combine, "Hook {name} (after_combine)"),
    "after_refine": (check_after_refine, "Hook {name} (after_refine)"),
    "custom_search": (check_custom_search, "Custom Search {name}"),
    "gene_caller": (check_gene_caller, "Gene Caller {name}"),
    "gene_caller_extra": (check_gene_caller_extra, "Gene Caller {name}"),
}


@click.command()
@click.argument("mode", type=click.Choice(list(CHECKS)))
@click.argument("name")
@click.argument("in_dir", type=click.Path(exists=True, file_okay=False, path_type=Path))
@click.argument(
    "out_dir", type=click.Path(exists=True, file_okay=False, path_type=Path)
)
@click.argument(
    "result_dir", type=click.Path(exists=True, file_okay=False, path_type=Path)
)
def main(mode, name, in_dir, out_dir, result_dir):
    check, what = CHECKS[mode]
    outputs, problems = check(name, in_dir, out_dir)
    if problems:
        sys.exit(
            f"{what.format(name=name)} broke its contract: " + "; ".join(problems) + "."
        )
    for result_name, output in outputs.items():
        (result_dir / result_name).parent.mkdir(parents=True, exist_ok=True)
        if isinstance(output, pl.DataFrame):
            output.write_csv(
                result_dir / result_name,
                separator="," if result_name.endswith(".csv") else "\t",
            )
        else:
            shutil.copy(output, result_dir / result_name)


if __name__ == "__main__":
    main()
