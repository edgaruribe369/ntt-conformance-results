#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -B figure.py
pdflatex -interaction=nonstopmode -halt-on-error main.tex
bibtex main
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
cp main.pdf Weyl-Fidelity.pdf
