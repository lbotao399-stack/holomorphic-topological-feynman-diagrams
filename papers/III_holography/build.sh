#!/bin/zsh
# Build Paper III and its Supplementary Material (one TeX process at a time).
#   1. preamble_common.tex = the preamble of main.tex up to the marker line (shared with the supplement);
#   2. supplement, bibtex, main (bibtex, two more passes), supplement again: the main text resolves
#      Supplementary Section S.x through xr-hyper (prefix S:), the supplement resolves main-text labels
#      through mainlabels.aux.
cd "$(dirname "$0")"
T=/Library/TeX/texbin
sed -n '1,/^%% ---- END SHARED PREAMBLE/p' main.tex > preamble_common.tex
labels() { grep '^\\newlabel' main.aux > mainlabels.aux 2>/dev/null || : > mainlabels.aux; }
run() { $T/pdflatex -interaction=nonstopmode -halt-on-error "$1" > /dev/null 2>&1; echo "pdflatex $1: exit $?"; }
bib() { $T/bibtex "$1" > "$1.bibtex.out" 2>&1; echo "bibtex $1: exit $?, warnings $(grep -c -i warning $1.blg 2>/dev/null)"; }
labels; run supplement.tex; bib supplement
run main.tex; bib main; run main.tex; run main.tex
labels; run supplement.tex; run supplement.tex
run main.tex
for f in main supplement; do
  echo "== $f.log"
  grep -nE "^! " $f.log | head -20
  echo "Overfull: $(grep -c Overfull $f.log)   Underfull: $(grep -c Underfull $f.log)   undefined references: $(grep -oE "Reference .[^']*' on page" $f.log | sort -u | wc -l | tr -d ' ')   undefined citations: $(grep -c 'Citation .* undefined' $f.log)   multiply defined: $(grep -c 'multiply defined' $f.log)   unresolved S: pointers: $(grep -c 'Unresolved pointer' $f.log)   unknown ghkeys: $(grep -c 'Unknown repository key' $f.log)"
  /opt/homebrew/bin/pdfinfo $f.pdf 2>/dev/null | grep Pages
done
