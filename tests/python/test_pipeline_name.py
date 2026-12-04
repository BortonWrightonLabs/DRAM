"""Nextflow's V2 config parser can't read manifest.name from other scopes, so
nextflow.config writes the pipeline name out in several places. Keep them in step."""

import re
from pathlib import Path

CONFIG = (Path(__file__).parents[2] / "nextflow.config").read_text()


def test_every_pipeline_name_matches_the_manifest():
    name = re.search(r"^\s*name\s*=\s*'([^']+)'", CONFIG, re.M).group(1)
    found = set(re.findall(r"\b[A-Za-z][\w-]*/dram\b", CONFIG)) - {"pipeline/dram"}
    assert found == {name}
