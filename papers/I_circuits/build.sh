#!/bin/zsh
# Build Paper I and its Supplementary Material (one TeX process at a time).
#   main:       pdflatex, bibtex (references.bib + ../companions.bib), pdflatex x3;
#   supplement: pdflatex x3 (no bibliography).
# The generated tables in generated/ are copies of notes/methods-paper/generated/ (written by
# notes/methods-paper/generate_tables.py from the exact certificates); they are not regenerated here.
cd "$(dirname "$0")"
TEX=/Library/TeX/texbin
export BIBINPUTS=".:..:${BIBINPUTS}"
run() { $TEX/pdflatex -interaction=nonstopmode -file-line-error "$1" > /dev/null 2>&1; echo "pdflatex $1: exit $?"; }
run main.tex
$TEX/bibtex main > /dev/null 2>&1; echo "bibtex main: exit $?"
run main.tex; run main.tex; run main.tex
run supplement.tex; run supplement.tex; run supplement.tex
for f in main supplement; do
  echo "== $f.log"
  grep -nE "^! |^[^:]+:[0-9]+: " $f.log | head -20
  echo "errors: $(grep -cE '^! |^[^:]+:[0-9]+: ' $f.log)   Overfull: $(grep -c Overfull $f.log)   undefined references: $(grep -oE "(Reference|Citation) .[^']*' on page" $f.log | sort -u | wc -l | tr -d ' ')   multiply defined: $(grep -c 'multiply defined' $f.log)"
  /opt/homebrew/bin/pdfinfo $f.pdf 2>/dev/null | grep Pages
done
[ -f main.blg ] && echo "bibtex warnings: $(grep -c '^Warning' main.blg)"
