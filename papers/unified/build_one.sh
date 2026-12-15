#!/bin/zsh
# Compile section files alone (for section writers): zsh build_one.sh sections/sNN_x.tex [sections/aNN_x.tex ...]
# Loads preamble.tex and macros/sNN.tex, macros/aNN.tex of the given files. Output in /private/tmp/unified_one/<first name>/.
# Reports errors, overfull boxes, prose blocks. Undefined references to other sections are expected.
cd "$(dirname "$0")"
P=$PWD; NAME=$(basename $1 .tex); W=/private/tmp/unified_one/$NAME
mkdir -p $W/bib; cp axiomatic.sty $W/
: > $W/bib/all.tex; for f in bib/[sa][0-9]*.tex(N); do print -r -- "\\input{$P/$f}" >> $W/bib/all.tex; done
{ print -r -- "\\input{$P/preamble}"
  for f in "$@"; do k=$(basename $f .tex | cut -d_ -f1); [ -f $P/macros/$k.tex ] && print -r -- "\\input{$P/macros/$k}"; done
  print -r -- "\\begin{document}"
  for f in "$@"; do print -r -- "\\input{$P/$f}"; done
  print -r -- "\\begin{proseexempt}\\input{$P/bibliography}\\end{proseexempt}"
  print -r -- "\\end{document}"; } > $W/one.tex
cd $W; export max_print_line=10000
for i in 1 2; do /Library/TeX/texbin/pdflatex -interaction=nonstopmode one.tex > /dev/null 2>&1; done
grep -nE "^! " one.log | head -20
grep -nE "^! " -A3 one.log | grep -E "^[0-9]+-l\.[0-9]+" | head -10
grep -E "Overfull" one.log | head -30
print -r -- "errors: $(grep -c '^! ' one.log)  overfull: $(grep -c Overfull one.log)  undefined citations: $(grep -cE 'Citation .* undefined' one.log)"
python3 ~/.claude/skills/axiomatic-formula-paper/scripts/prose_report.py one.log one.pdf | tail -6
pdfinfo one.pdf 2>/dev/null | grep Pages; print -r -- "pdf: $W/one.pdf"
