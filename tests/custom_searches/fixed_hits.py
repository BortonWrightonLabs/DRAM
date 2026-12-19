#!/usr/bin/env python3
"""Example Custom Search: "searches" by looking genes up in a table of fixed hits.

    fixed_hits.py IN OUT HITS_TSV --name NAME [--no-id]

HITS_TSV plays the tool's database (the Custom Search's files): query_id, target and score.
For each IN/<x>.faa, writes OUT/<x>.tsv with query_id, NAME_id and NAME_bitScore for its genes.
--no-id leaves out NAME_id, which breaks the Custom Search contract (for the tests).
"""

from pathlib import Path

import click
import polars as pl


@click.command()
@click.argument("in_dir", type=click.Path(path_type=Path))
@click.argument("out_dir", type=click.Path(path_type=Path))
@click.argument("hits_tsv", type=click.Path(path_type=Path))
@click.option("--name", required=True)
@click.option("--no-id", is_flag=True)
def main(in_dir, out_dir, hits_tsv, name, no_id):
    hits = pl.read_csv(hits_tsv, separator="\t").rename(
        {"target": f"{name}_id", "score": f"{name}_bitScore"}
    )
    if no_id:
        hits = hits.drop(f"{name}_id")
    for faa in in_dir.glob("*.faa"):
        genes = [
            line[1:].split()[0]
            for line in faa.read_text().splitlines()
            if line.startswith(">")
        ]
        hits.filter(pl.col("query_id").is_in(genes)).write_csv(
            out_dir / f"{faa.stem}.tsv", separator="\t"
        )


if __name__ == "__main__":
    main()
