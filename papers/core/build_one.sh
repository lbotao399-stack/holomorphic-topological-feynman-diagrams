#!/bin/zsh
# Compile section files alone (for section writers): zsh build_one.sh sections/sNN_x.tex [sections/...]
# Loads preamble.tex and macros/sNN.tex of the given files. Output in /private/tmp/core_one/<first name>/.
# Reports errors, overfull boxes, prose blocks, pages. Undefined references to other sections are expected.
cd "$(dirname "$0")"
P=$PWD; NAME=$(basename $1 .tex); W=/private/tmp/core_one/$NAME
mkdir -p $W/bib $W/sections; cp axiomatic.sty $W/
: > $W/bib/all.tex; for f in bib/[sa][0-9]*.tex(N); do print -r -- "\\input{$P/$f}" >> $W/bib/all.tex; done
for f in sections/*.tex(N); do ln -sf $P/$f $W/sections/; done
{ print -r -- "\\def\\CoreDir{$P/}"
  print -r -- "\\input{$P/preamble}"
  for f in "$@"; do k=$(basename $f .tex | cut -d_ -f1); [ -f $P/macros/$k.tex ] && print -r -- "\\input{$P/macros/$k}"; done
  print -r -- "\\begin{document}"
  for f in "$@"; do print -r -- "\\input{$P/$f}"; done
  print -r -- "\\end{document}"; } > $W/one.tex
cd $W; export max_print_line=10000
for i in 1 2; do /Library/TeX/texbin/pdflatex -interaction=nonstopmode one.tex > /dev/null 2>&1; done
grep -nE "^! " -A3 one.log | head -20
grep -E "Overfull" one.log | head -20
grep -E "Unknown unified label" one.log | head
print -r -- "errors: $(grep -c '^! ' one.log)  overfull: $(grep -c Overfull one.log)  unknown-U: $(grep -c 'Unknown unified label' one.log)"
python3 ~/.claude/skills/axiomatic-formula-paper/scripts/prose_report.py one.log one.pdf | tail -6
pdfinfo one.pdf 2>/dev/null | grep Pages; print -r -- "pdf: $W/one.pdf"
