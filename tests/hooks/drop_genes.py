#!/usr/bin/env python3
"""Example after_combine Hook: drops the genes named with --drop, and adds to hook_trail.

    drop_genes.py IN OUT --drop QUERY_ID [--drop QUERY_ID ...]

hook_trail comes from an earlier Hook, so this one fails unless it runs after it.
"""

from pathlib import Path

import click
import polars as pl


@click.command()
@click.argument("in_dir", type=click.Path(path_type=Path))
@click.argument("out_dir", type=click.Path(path_type=Path))
@click.option("--drop", multiple=True)
def main(in_dir, out_dir, drop):
    annotations = pl.read_csv(
        in_dir / "raw-annotations.tsv", separator="\t", infer_schema=False
    )
    annotations = annotations.filter(~pl.col("query_id").is_in(drop)).with_columns(
        hook_trail=pl.col("hook_trail") + ",drop_genes"
    )
    annotations.write_csv(out_dir / "raw-annotations.tsv", separator="\t")


if __name__ == "__main__":
    main()
