"""A custom rule function for the synthetic fixture test (refine_values.nf.test)."""

from dram_rules.rules_api import GeneSet, PerSample, rule_function


@rule_function
def majority(genes: GeneSet) -> PerSample:
    """More than half of the set's parts are present."""
    return genes.present.mean(axis=1) > 0.5
