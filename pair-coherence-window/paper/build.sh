#!/bin/sh
# Copyright (c) 2026 Edgar Uribe
# SPDX-License-Identifier: MIT
set -eu
cd "$(dirname "$0")"
MPLCONFIGDIR="$(pwd)/.mplconfig" python3 -B ../make_figure.py
pdflatex -interaction=nonstopmode -halt-on-error main.tex
bibtex main
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
cp main.pdf Pair-Coherence-Window.pdf

