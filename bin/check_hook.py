#!/usr/bin/env python
"""Check a Hook's output against its Hook Point's contract; write what passes to RESULT.

    check_hook.py HOOK_POINT NAME IN OUT RESULT

A Hook may add columns, change values and drop rows. It may not drop the key columns
or add genes DRAM doesn't have.

- gene_caller: IN holds a batch of genomes' contigs as <genome>.fa; a custom Gene Caller writes
  OUT/<genome>.faa, .fna and .gff, with Prodigal's .faa headers and genes named <contig>_<number>,
  and a .fna record and a GFF ID= for each .faa gene. RESULT gets <genome>_called_genes.*.
  It may also write extra_annotations.tsv (query_id, the FASTA column and any new columns, for
  any genes), which RESULT gets too.
- gene_caller_extra: IN holds raw-annotations.tsv, OUT the Gene Caller's checked
  extra_annotations.tsv files, one per batch; RESULT gets raw-annotations.tsv with them merged.
- after_call: IN holds one genome's called genes (.faa, and .fna and .gff when DRAM has them);
  each must come back under its name. A Hook may drop genes, but a gene in two of the files
  stays in both or leaves both.
- after_search: IN holds one database's formatted hits, one CSV per genome; each must come
  back under its name, keeping query_id (the genome is in the file name).
- custom_search: IN holds a batch of genomes' .faa files; a Custom Search NAME writes
  OUT/<faa name without .faa>.tsv for each, with query_id, NAME_id and only NAME_* columns,
  hitting only the genome's genes. RESULT gets <genome>___NAME_hits.csv, which combine reads.
- after_combine: IN holds raw-annotations.tsv, keyed by query_id and the FASTA column. New
  genes go in extra_annotations.tsv instead, merged here by query_id.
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
# What parse_faa.sh and combine read from a .faa header: the gene <contig>_<number>, start, stop,
# strand, and Prodigal's ID=<anything>_<number>
PRODIGAL_HEADER = re.compile(r"\S+_\d+ # \d+ # \d+ # -?1 # ID=[^;\s]*_\d+(;|\s|$)")
GENE_FILES = (".faa", ".fna", ".gff")


def read(path, separator="\t"):
    return pl.read_csv(path, separator=separator, infer_schema=False)


def listed(values, most=5):
    values = sorted(values)
    more = f" and {len(values) - most} more" if len(values) > most else ""
    return ", ".join(values[:most]) + more


def check_after_combine(before, out_dir):
    """The Hook's raw-annotations.tsv, checked; the reasons it fails, if any."""
    path = out_dir / "raw-annotations.tsv"
    if not path.exists():
        return None, [
            f"it wrote no raw-annotations.tsv in OUT (it wrote: {listed(p.name for p in out_dir.iterdir()) or 'nothing'})"
        ]
    after = read(path)
    missing = [k for k in KEYS if k not in after.columns]
    if missing:
        return None, [
            f"its raw-annotations.tsv has no {', '.join(missing)} column; a Hook may not drop the key columns"
        ]
    problems = []
    known = dict(zip(before["query_id"], before[FASTA_COLUMN]))
    new = set(after["query_id"]) - set(known)
    if new:
        problems.append(
            f"it added genes DRAM doesn't have ({listed(new)}); put new genes in {EXTRA}"
        )
    moved = {
        q
        for q, f in zip(after["query_id"], after[FASTA_COLUMN])
        if q in known and known[q] != f
    }
    if moved:
        problems.append(f"it changed the {FASTA_COLUMN} of genes ({listed(moved)})")
    if after["query_id"].is_duplicated().any():
        problems.append("it repeated genes in raw-annotations.tsv")
    return after, problems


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


def returned_files(in_dir, out_dir, extra_hint):
    """The names in IN, and the reasons OUT doesn't hold exactly those."""
    names = {p.name for p in in_dir.iterdir()}
    written = {p.name for p in out_dir.iterdir()}
    problems = []
    if written - names:
        problems.append(
            f"it wrote files DRAM doesn't read ({listed(written - names)}); {extra_hint}"
        )
    if names - written:
        problems.append(
            f"it gave back no {listed(names - written)}; write every file in IN to OUT"
        )
    return names, problems


def check_after_call(in_dir, out_dir, result_dir):
    """Copy the genome's checked gene files to result_dir; the reasons they fail, if any."""
    names, problems = returned_files(
        in_dir, out_dir, f"new genes go in {EXTRA} at after_combine"
    )
    if problems:
        return problems
    before = {name: gene_ids(in_dir / name) for name in names}
    after = {name: gene_ids(out_dir / name) for name in names}
    for name in sorted(names):
        new = after[name] - before[name]
        if new:
            problems.append(f"its {name} has genes DRAM didn't call ({listed(new)})")
    for a, b in itertools.combinations(sorted(names), 2):
        both = before[a] & before[b]
        uneven = (after[a] ^ after[b]) & both
        if uneven:
            problems.append(
                f"it kept genes in one of {a} and {b} but not the other ({listed(uneven)}); drop a gene from every file"
            )
    if not problems:
        for name in names:
            shutil.copy(out_dir / name, result_dir / name)
    return problems


def check_gene_caller(in_dir, out_dir, result_dir):
    """Copy each genome's checked genes to result_dir as <genome>_called_genes.*; the reasons they fail, if any."""
    genomes = {p.stem: p for p in in_dir.iterdir()}
    expected = {f"{g}{ext}" for g in genomes for ext in GENE_FILES}
    written = {p.name for p in out_dir.iterdir()} - {EXTRA}
    problems = []
    if (out_dir / EXTRA).exists():
        extra = read(out_dir / EXTRA)
        missing = [k for k in KEYS if k not in extra.columns]
        if missing:
            problems.append(f"its {EXTRA} has no {', '.join(missing)} column")
        else:
            strays = set(extra[FASTA_COLUMN]) - set(genomes)
            if strays:
                problems.append(
                    f"its {EXTRA} has {FASTA_COLUMN} values not in IN ({listed(strays)}); use the genome, the .fa name without .fa"
                )
    if written - expected:
        problems.append(
            f"it wrote files DRAM doesn't read ({listed(written - expected)}); "
            "write <genome>.faa, .fna and .gff for each <genome>.fa in IN, and nothing else"
        )
    if expected - written:
        problems.append(f"it wrote no {listed(expected - written)}")
    if problems:
        return problems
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
        for ext in GENE_FILES[1:]:
            missing = genes - gene_ids(out_dir / f"{genome}{ext}")
            if missing:
                problems.append(
                    f"its {genome}{ext} has no {'record' if ext == '.fna' else 'ID='} for genes in {faa.name} ({listed(missing)})"
                )
    if not problems:
        for genome in genomes:
            for ext in GENE_FILES:
                shutil.copy(
                    out_dir / f"{genome}{ext}",
                    result_dir / f"{genome}_called_genes{ext}",
                )
        if (out_dir / EXTRA).exists():
            shutil.copy(out_dir / EXTRA, result_dir / EXTRA)
    return problems


def check_after_search(in_dir, out_dir, result_dir):
    """Copy each genome's checked hits to result_dir; the reasons they fail, if any."""
    names, problems = returned_files(
        in_dir, out_dir, f"new genes go in {EXTRA} at after_combine"
    )
    for name in sorted(names & {p.name for p in out_dir.iterdir()}):
        after = read(out_dir / name, separator=",")
        if "query_id" not in after.columns:
            problems.append(
                f"its {name} has no query_id column; a Hook may not drop the key columns"
            )
            continue
        new = set(after["query_id"]) - set(
            read(in_dir / name, separator=",")["query_id"]
        )
        if new:
            problems.append(
                f"its {name} has hits for genes the search didn't hit ({listed(new)})"
            )
    if not problems:
        for name in names:
            shutil.copy(out_dir / name, result_dir / name)
    return problems


def check_custom_search(name, in_dir, out_dir, result_dir):
    """Write each genome's checked hits to result_dir; the reasons they fail, if any."""
    faas = {f"{p.stem}.tsv": p for p in in_dir.iterdir()}
    written = {p.name for p in out_dir.iterdir()}
    problems = []
    if written - set(faas):
        problems.append(
            f"it wrote files DRAM doesn't read ({listed(written - set(faas))}); "
            "write one <.faa name without .faa>.tsv per .faa in IN, and nothing else"
        )
    if set(faas) - written:
        problems.append(f"it wrote no {listed(set(faas) - written)}")
    hits_by_genome = {}
    for tsv in sorted(set(faas) & written):
        hits = read(out_dir / tsv)
        missing = [c for c in ("query_id", f"{name}_id") if c not in hits.columns]
        if missing:
            problems.append(f"its {tsv} has no {', '.join(missing)} column")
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
        hits_by_genome[faas[tsv].stem.split("_called_genes")[0]] = hits
    if not problems:
        for genome, hits in hits_by_genome.items():
            hits.write_csv(result_dir / f"{genome}___{name}_hits.csv")
    return problems


def merge_extra(annotations, extra):
    """Outer-join extra_annotations.tsv on the key columns; the reasons it fails, if any."""
    missing = [k for k in KEYS if k not in extra.columns]
    if missing:
        return None, [f"its {EXTRA} has no {', '.join(missing)} column"]
    shared = set(extra.columns) & set(annotations.columns) - set(KEYS)
    if shared:
        return None, [
            f"its {EXTRA} repeats columns of raw-annotations.tsv ({listed(shared)}); change those in raw-annotations.tsv"
        ]
    merged = annotations.join(extra, on=KEYS, how="full", coalesce=True)
    if merged["query_id"].is_duplicated().any():
        return None, [
            f"its {EXTRA} gives genes a different {FASTA_COLUMN} from raw-annotations.tsv"
        ]
    return merged, []


@click.command()
@click.argument("hook_point")
@click.argument("name")
@click.argument("in_dir", type=click.Path(exists=True, file_okay=False, path_type=Path))
@click.argument(
    "out_dir", type=click.Path(exists=True, file_okay=False, path_type=Path)
)
@click.argument(
    "result_dir", type=click.Path(exists=True, file_okay=False, path_type=Path)
)
def main(hook_point, name, in_dir, out_dir, result_dir):
    if hook_point == "custom_search":
        problems = check_custom_search(name, in_dir, out_dir, result_dir)
    elif hook_point == "gene_caller":
        problems = check_gene_caller(in_dir, out_dir, result_dir)
    elif hook_point == "gene_caller_extra":
        annotations, problems = read(in_dir / "raw-annotations.tsv"), []
        extras = [read(p) for p in sorted(out_dir.iterdir())]
        if extras:
            annotations, problems = merge_extra(
                annotations, pl.concat(extras, how="diagonal")
            )
        if not problems:
            annotations.write_csv(result_dir / "raw-annotations.tsv", separator="\t")
    elif hook_point == "after_call":
        problems = check_after_call(in_dir, out_dir, result_dir)
    elif hook_point == "after_search":
        problems = check_after_search(in_dir, out_dir, result_dir)
    elif hook_point == "after_combine":
        annotations, problems = check_after_combine(
            read(in_dir / "raw-annotations.tsv"), out_dir
        )
        if not problems and (out_dir / EXTRA).exists():
            annotations, problems = merge_extra(annotations, read(out_dir / EXTRA))
        if not problems:
            annotations.write_csv(result_dir / "raw-annotations.tsv", separator="\t")
    else:
        raise click.UsageError(f"unknown Hook Point {hook_point}")
    if problems:
        what = {
            "custom_search": f"Custom Search {name}",
            "gene_caller": f"Gene Caller {name}",
            "gene_caller_extra": f"Gene Caller {name}",
        }.get(hook_point, f"Hook {name} ({hook_point})")
        sys.exit(f"{what} broke its contract: " + "; ".join(problems) + ".")


if __name__ == "__main__":
    main()
