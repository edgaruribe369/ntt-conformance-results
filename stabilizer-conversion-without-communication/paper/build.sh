#!/bin/sh
# Copyright (c) 2027 Edgar Uribe
# SPDX-License-Identifier: MIT
set -eu
paper_dir=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
case ${1:-build} in
  build|--check) mode=${1:-build} ;;
  *) printf '%s\n' 'Usage: sh paper/build.sh [--check]' >&2; exit 2 ;;
esac
build_dir=$(mktemp -d "$paper_dir/.build.XXXXXXXX")
trap 'rm -rf "$build_dir"' 0
export SOURCE_DATE_EPOCH=1798790400
cp "$paper_dir/main.tex" "$paper_dir/references.bib" "$build_dir"
output="$paper_dir/Stabilizer-Conversion-Without-Communication.pdf"
cd "$build_dir"
pdflatex -interaction=nonstopmode -halt-on-error main.tex
bibtex main
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
if [ "$mode" = --check ]; then
  cmp main.pdf "$output"
else
  cp main.pdf "$output"
fi
