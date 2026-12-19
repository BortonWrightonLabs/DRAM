#!/usr/bin/env python3
"""Example after_refine Hook: gives back Refine's folders, adds a hook_note column to
SUMMARIZE/topic_summary.tsv, and writes a table of its own in OUT/extras.

    refine_note.py IN OUT
"""

import shutil
import sys
from pathlib import Path

import pandas as pd

in_dir, out_dir = map(Path, sys.argv[1:3])
shutil.copytree(in_dir, out_dir, dirs_exist_ok=True)
table = out_dir / "SUMMARIZE/topic_summary.tsv"
summary = pd.read_csv(table, sep="\t", dtype=str)
summary["hook_note"] = "refine_note"
summary.to_csv(table, sep="\t", index=False)
(out_dir / "extras").mkdir()
(out_dir / "extras/genes.tsv").write_text(f"genes\n{len(summary)}\n")
