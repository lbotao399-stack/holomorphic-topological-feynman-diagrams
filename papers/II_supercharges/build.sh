#!/bin/zsh
# Build Paper II and its Supplementary Material, one TeX process at a time.
#   preamble_common.tex = preamble of main.tex up to the marker line (shared with the supplement);
#   main resolves Supplementary Section S.x through xr-hyper (prefix S:), the supplement resolves
#   main-text labels through mainlabels.aux; ../companions.bib is found through BIBINPUTS.
cd "$(dirname "$0")"
export PATH="/Library/TeX/texbin:$PATH"
export BIBINPUTS=".:..:${BIBINPUTS}"
sed -n '1,/^%% ---- END SHARED PREAMBLE/p' main.tex | grep -v 'END SHARED PREAMBLE' > preamble_common.tex
labels() { grep '^\\newlabel' main.aux > mainlabels.aux 2>/dev/null || : > mainlabels.aux; }
run() { pdflatex -interaction=nonstopmode -halt-on-error "$1" > /dev/null 2>&1; echo "pdflatex $1: exit $?"; }
bib() { bibtex "$1" > "$1.bibtex.out" 2>&1; echo "bibtex $1: exit $?"; }
[ -f main.aux ] || run main.tex
labels; run supplement.tex; bib supplement; run supplement.tex
run main.tex; bib main; run main.tex; run main.tex
labels; run supplement.tex; run supplement.tex
run main.tex
for f in main supplement; do
  echo "== $f"
  grep -nE "^! " $f.log | head -20
  echo "errors: $(grep -c '^! ' $f.log)   Overfull: $(grep -c Overfull $f.log)   undefined references: $(grep -oE "(Reference|Citation) .[^']*' on page" $f.log | sort -u | wc -l | tr -d ' ')   multiply defined: $(grep -c 'multiply defined' $f.log)   unresolved pointers: $(grep -c 'Unresolved pointer' $f.log)   unknown keys: $(grep -c 'Unknown repository key' $f.log)"
  grep -E "^Warning|error" $f.blg 2>/dev/null | head -5
  /opt/homebrew/bin/pdfinfo $f.pdf 2>/dev/null | grep Pages
done
