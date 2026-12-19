#!/usr/bin/env python3
"""Example after_call Hook: drops the gene --gene from a genome's .faa, .fna and .gff.

    drop_gene.py IN OUT --gene GENE_ID [--faa-only]

--faa-only leaves the gene in the .fna and .gff, which breaks the after_call contract (for the tests).
"""

import re
from pathlib import Path

import click


def without(path, gene):
    """The file's text without the gene's FASTA record or GFF lines."""
    kept, in_gene = [], False
    for line in path.read_text().splitlines(keepends=True):
        if line.startswith(">"):
            in_gene = line[1:].split()[0] == gene
        elif "\t" in line and re.search(
            rf"(^|;)\s*ID={re.escape(gene)}(;|$)", line.split("\t")[-1].strip()
        ):
            continue
        if not in_gene:
            kept.append(line)
    return "".join(kept)


@click.command()
@click.argument("in_dir", type=click.Path(path_type=Path))
@click.argument("out_dir", type=click.Path(path_type=Path))
@click.option("--gene", required=True)
@click.option("--faa-only", is_flag=True)
def main(in_dir, out_dir, gene, faa_only):
    for path in in_dir.iterdir():
        drop = path.suffix == ".faa" or not faa_only
        (out_dir / path.name).write_text(
            without(path, gene) if drop else path.read_text()
        )


if __name__ == "__main__":
    main()
