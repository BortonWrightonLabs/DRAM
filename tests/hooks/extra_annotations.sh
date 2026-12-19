#!/bin/sh
# Example after_combine Hook in shell: leaves raw-annotations.tsv as it is, and adds a gene DRAM
# didn't call, plus a column for one it did, through extra_annotations.tsv. Writes a file of its
# own in OUT/extras, which DRAM publishes.
cp "$1/raw-annotations.tsv" "$2/raw-annotations.tsv"
printf 'query_id\tinput_fasta\textra_note\nsynthetic_01_scaffold_0001_2\tsynthetic_01\tknown gene\nsynthetic_01_extra_1\tsynthetic_01\tnew gene\n' > "$2/extra_annotations.tsv"
mkdir "$2/extras" && printf 'hook\nextra\n' > "$2/extras/note.tsv"
