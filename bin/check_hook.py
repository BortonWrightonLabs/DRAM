#!/usr/bin/env python
"""Check a Hook's output against its Hook Point's contract; merge its extra_annotations.tsv.

    check_hook.py HOOK_POINT NAME IN OUT RESULT

A Hook may add columns, change values and drop rows. It may not drop the key columns
(query_id and the FASTA column) or add genes DRAM doesn't have; genes go in
extra_annotations.tsv instead, merged here by query_id.
"""

import os
import sys
from pathlib import Path

import click
import polars as pl

FASTA_COLUMN = os.getenv("FASTA_COLUMN", "input_fasta")
KEYS = ["query_id", FASTA_COLUMN]
EXTRA = "extra_annotations.tsv"


def read(path):
    return pl.read_csv(path, separator="\t", infer_schema=False)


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


def merge_extra(annotations, path):
    """Outer-join extra_annotations.tsv on the key columns; the reasons it fails, if any."""
    extra = read(path)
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
@click.argument("result", type=click.Path(path_type=Path))
def main(hook_point, name, in_dir, out_dir, result):
    if hook_point != "after_combine":
        raise click.UsageError(f"unknown Hook Point {hook_point}")
    annotations, problems = check_after_combine(
        read(in_dir / "raw-annotations.tsv"), out_dir
    )
    if not problems and (out_dir / EXTRA).exists():
        annotations, problems = merge_extra(annotations, out_dir / EXTRA)
    if problems:
        sys.exit(
            f"Hook {name} ({hook_point}) broke its contract: "
            + "; ".join(problems)
            + "."
        )
    annotations.write_csv(result, separator="\t")


if __name__ == "__main__":
    main()
