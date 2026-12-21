#!/usr/bin/env python3
"""Example after_combine Hook: adds a hook_label column, read from the file it is given, and
writes a file of its own in OUT/extras.

    add_column.py IN OUT LABEL_FILE

It imports everything DRAM promises in the default Hook environment, so it fails if one goes.
"""

import sys
from pathlib import Path

import click  # noqa: F401
import pandas as pd
import polars  # noqa: F401
from dram_rules.rules_api import parse_ids  # noqa: F401

in_dir, out_dir, label_file = map(Path, sys.argv[1:4])
annotations = pd.read_csv(in_dir / "raw-annotations.tsv", sep="\t", dtype=str)
annotations["hook_label"] = label_file.read_text().strip()
annotations["hook_trail"] = "add_column"
annotations.to_csv(out_dir / "raw-annotations.tsv", sep="\t", index=False)
(out_dir / "extras").mkdir()
(out_dir / "extras/note.tsv").write_text("hook\nadd_column\n")
