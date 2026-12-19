#!/usr/bin/env python3
"""Example of a Hook that breaks the after_combine contract: it drops the query_id column."""

import sys
from pathlib import Path

import polars as pl

in_dir, out_dir = map(Path, sys.argv[1:3])
pl.read_csv(in_dir / "raw-annotations.tsv", separator="\t", infer_schema=False).drop(
    "query_id"
).write_csv(out_dir / "raw-annotations.tsv", separator="\t")
