#!/bin/bash
# Assemble mccb2d_arxiv.tex from parts/ and compile (bibliography is embedded).
cd "$(dirname "$0")"
pdflatex -interaction=nonstopmode mccb2d_arxiv.tex >/dev/null && pdflatex -interaction=nonstopmode mccb2d_arxiv.tex | grep -E "Output written|undefined"
