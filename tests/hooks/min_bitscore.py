#!/usr/bin/env python3
"""Example after_search Hook: drops hits scoring under --min in any bit score column.

    min_bitscore.py IN OUT --min SCORE

IN holds one database's formatted hits, one CSV per genome; each goes back to OUT under its name.
"""

from pathlib import Path

import click
import polars as pl


@click.command()
@click.argument("in_dir", type=click.Path(path_type=Path))
@click.argument("out_dir", type=click.Path(path_type=Path))
@click.option("--min", "minimum", type=float, required=True)
def main(in_dir, out_dir, minimum):
    for hits_file in in_dir.iterdir():
        hits = pl.read_csv(hits_file, infer_schema=False)
        scores = [c for c in hits.columns if c.endswith("bitScore")]
        kept = hits.filter(
            pl.all_horizontal(pl.col(c).cast(pl.Float64) >= minimum for c in scores)
        )
        kept.write_csv(out_dir / hits_file.name)


if __name__ == "__main__":
    main()
