#!/bin/sh
# Build from the checked-in index. Its source is notation.tsv.
set -eu
cd "$(dirname "$0")"
export max_print_line=10000
if [ -d /Library/TeX/texbin ]; then PATH="/Library/TeX/texbin:$PATH"; fi
if [ -n "${AXIOMATIC_SCRIPTS:-}" ]; then
    python3 "$AXIOMATIC_SCRIPTS/first_use.py" .
    python3 "$AXIOMATIC_SCRIPTS/notation_index.py" .
    # The numbered section heading lives in s95_notation.tex.
    sed '1d' notation_index.tex > notation_index.tmp
    mv notation_index.tmp notation_index.tex
fi
for pass in 1 2 3; do
    pdflatex -halt-on-error -interaction=nonstopmode main.tex > /dev/null || {
        tail -40 main.log
        exit 1
    }
done
if grep -E '^! |Overfull|LaTeX Warning: (Reference|Citation|There were undefined)|multiply defined|^pdfTeX warning|Prose block of' main.log; then
    exit 1
fi
grep 'axiomatic: prose check passed' main.log
if [ -n "${AXIOMATIC_SCRIPTS:-}" ]; then
    python3 "$AXIOMATIC_SCRIPTS/prose_report.py" main.log main.pdf
fi
grep 'Output written' main.log
