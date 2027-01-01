#!/bin/sh
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
set -eu
script_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
build_dir=$(mktemp -d "$script_dir/.build.XXXXXXXX")
trap 'rm -r -- "$build_dir"' EXIT
cp "$script_dir/main.tex" "$script_dir/references.bib" "$build_dir/"
export SOURCE_DATE_EPOCH=1798790400
export FORCE_SOURCE_DATE=1
cd "$build_dir"
pdflatex -halt-on-error -interaction=nonstopmode main.tex
bibtex main
pdflatex -halt-on-error -interaction=nonstopmode main.tex
pdflatex -halt-on-error -interaction=nonstopmode main.tex
target="$script_dir/Wigner-Negativity-and-Assisted-Entanglement-in-Mixed-Stabilizer-States.pdf"
if [ "${1-}" = "--check" ]; then
    cmp -- main.pdf "$target"
else
    cp -- main.pdf "$target"
fi
