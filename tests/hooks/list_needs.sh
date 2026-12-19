#!/usr/bin/env bash
# Example after_refine Hook with needs: gives back IN unchanged, and lists the files DRAM linked
# for its needs in OUT/extras/needs.txt.
#
#     list_needs.sh IN OUT
set -euo pipefail
cp -rL "$1"/. "$2"/
mkdir "$2/extras"
printf "%s\n" GENES/* GFFS/* RNAS/* > "$2/extras/needs.txt"  # globs sort
