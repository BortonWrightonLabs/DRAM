#!/usr/bin/env python
import time
from contextlib import ExitStack
from itertools import chain
import pyhmmer
import click
from pathlib import Path

alphabet = pyhmmer.easel.Alphabet.amino()


@click.command()
@click.option(
    "--hmm",
    type=str,
    help="Path glob to the HMM db.",
)
@click.option(
    "--input_file",
    type=click.Path(exists=True),
    help="Path to the input fasta to search against",
)
@click.option("--e_value", type=float, help="e value cutoff for filtering")
@click.option("--t_value", type=float, help="bitscore cutoff for filtering")
@click.option(
    "--cut_ga",
    is_flag=True,
    help="Use each profile's own gathering cut-offs (Pfam's GA lines) instead of --e_value/--t_value.",
)
@click.option(
    "--output_file",
    type=click.Path(),
    help="Path to output file",
)
@click.option(
    "--descriptions_file",
    type=click.Path(),
    help="Path to write the DESC line of each profile with hits: name, tab, description.",
)
@click.option("--cpus", type=int, help="number of cpu core to run HMMER with")
@click.option(
    "--F1", "f1", type=float, help="MSV filter P-value threshold (HMMER default 0.02)"
)
@click.option(
    "--F2",
    "f2",
    type=float,
    help="Viterbi filter P-value threshold (HMMER default 1e-3)",
)
@click.option(
    "--F3",
    "f3",
    type=float,
    help="Forward filter P-value threshold (HMMER default 1e-5)",
)
def main(
    hmm,
    input_file,
    e_value,
    t_value,
    cut_ga,
    output_file,
    descriptions_file,
    cpus,
    f1,
    f2,
    f3,
):
    t1 = time.time()

    hmm = Path(hmm)
    if hmm.is_dir():  # if directory passed, glob all hmms in dir
        hmm = hmm / "*.hmm"
    if "*" in str(hmm) or "?" in str(hmm):  # check if path is glob path
        hmm_paths = hmm.parent.glob(hmm.name)
    else:
        hmm_paths = [hmm]

    kw = {}
    if cut_ga:
        kw["bit_cutoffs"] = "gathering"
    elif t_value:
        kw["T"] = t_value
    elif e_value:
        kw["E"] = e_value
    kw.update({k: v for k, v in (("F1", f1), ("F2", f2), ("F3", f3)) if v is not None})

    descriptions = {}
    # Stream profiles into hmmsearch rather than holding them all (KOfam: 4.4 -> 1.4 GB peak).
    with ExitStack() as stack, open(output_file, "wb") as out_fh:
        hmms = chain.from_iterable(
            stack.enter_context(pyhmmer.plan7.HMMFile(path)) for path in hmm_paths
        )
        with pyhmmer.easel.SequenceFile(
            input_file, digital=True, alphabet=alphabet
        ) as sf:
            seqs = pyhmmer.easel.DigitalSequenceBlock(alphabet)
            seqs.extend(sf)
            first = True
            try:
                for hits in pyhmmer.hmmer.hmmsearch(hmms, seqs, cpus=cpus, **kw):
                    hits.write(out_fh, format="domains", header=first)
                    first = False
                    # hmmsearch's table has no field for the profile's own description
                    if len(hits) and hits.query.description:
                        descriptions[hits.query.name] = hits.query.description
            except pyhmmer.errors.MissingCutoffs as error:
                raise click.ClickException(
                    f"{error}. --cut_ga (ext.cut_ga on HMM_SEARCH) needs a GA line in every profile of {hmm}."
                ) from error
            # total = sum(len(hits) for hits in pyhmmer.hmmer.hmmsearch(hmms, seqs, cpus=8, E=1e-15))
            print(f"pyhmmer search completed in {time.time() - t1:.3} seconds")
    if descriptions_file:
        with open(descriptions_file, "w") as out:
            out.writelines(f"{name}\t{d}\n" for name, d in descriptions.items())


if __name__ == "__main__":
    main()
