#!/usr/bin/env python3
"""An example custom Gene Caller: pyrodigal on each IN/<genome>.fa, written to OUT/<genome>.faa, .fna, .gff.

pyrodigal already writes Prodigal's formats, with GFF IDs named after the genes; a wrapper for
another tool converts its output to them here.

    pyrodigal_caller.py IN OUT [--drop-fna-record] [--extra COLUMN]

--drop-fna-record leaves each genome's first gene out of its .fna, which breaks the contract.
--extra COLUMN writes OUT/extra_annotations.tsv: COLUMN set for each genome's first gene, and a
row for a feature the .faa lacks (<genome>_trna_1), as a caller adds its own annotations.
"""

import os
import subprocess
import sys
from pathlib import Path

in_dir, out_dir, *options = sys.argv[1:]
extra_rows = []
for fasta in sorted(Path(in_dir).glob("*.fa")):
    out = Path(out_dir) / fasta.stem
    subprocess.run(
        [
            "pyrodigal",
            "-i",
            fasta,
            "-p",
            "meta",
            "-f",
            "gff",
            "-o",
            f"{out}.gff",
            "-a",
            f"{out}.faa",
            "-d",
            f"{out}.fna",
            "-j",
            os.environ.get("DRAM_CPUS", "1"),
        ],
        check=True,
    )
    if "--drop-fna-record" in options:
        records = Path(f"{out}.fna").read_text().split(">")[2:]
        Path(f"{out}.fna").write_text("".join(">" + r for r in records))
    first_gene = Path(f"{out}.faa").read_text().split(maxsplit=1)[0][1:]
    extra_rows += [
        f"{first_gene}\t{fasta.stem}\tfirst gene",
        f"{fasta.stem}_trna_1\t{fasta.stem}\ttRNA",
    ]
if "--extra" in options:
    column = options[options.index("--extra") + 1]
    Path(out_dir, "extra_annotations.tsv").write_text(
        "\n".join([f"query_id\tinput_fasta\t{column}", *extra_rows]) + "\n"
    )
