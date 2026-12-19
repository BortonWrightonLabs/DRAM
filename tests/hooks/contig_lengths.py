#!/usr/bin/env python3
"""Example after_combine Hook with needs: ['fastas']: adds hook_contig_length, each gene's contig
length read from FASTAS/<genome>.fa, which DRAM links next to IN.

    contig_lengths.py IN OUT
"""

import sys
from pathlib import Path

import pandas as pd

in_dir, out_dir = map(Path, sys.argv[1:3])
lengths = {}
for fasta in Path("FASTAS").glob("*.fa"):
    genome = fasta.name.removesuffix(".fa")
    for record in fasta.read_text().split(">")[1:]:
        header, *lines = record.splitlines()
        # --rename's contigs are <genome>_<contig>; the scaffold column drops the genome
        contig = header.split()[0].removeprefix(f"{genome}_")
        lengths[(genome, contig)] = sum(len(line.strip()) for line in lines)

annotations = pd.read_csv(in_dir / "raw-annotations.tsv", sep="\t", dtype=str)
annotations["hook_contig_length"] = [
    lengths[key] for key in zip(annotations["input_fasta"], annotations["scaffold"])
]
annotations.to_csv(out_dir / "raw-annotations.tsv", sep="\t", index=False)
