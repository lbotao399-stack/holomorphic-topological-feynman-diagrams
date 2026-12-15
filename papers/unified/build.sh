#!/bin/zsh
# Build: macros, notation, three pdflatex passes, overfull/undefined report, prose check, first-use check, page count.
cd "$(dirname "$0")"
export max_print_line=10000
SK=~/.claude/skills/axiomatic-formula-paper/scripts
for f in macros/[sa][0-9]*.tex(N); do print -r -- "\\input{$f}"; done > macros/all.tex
for f in bib/[sa][0-9]*.tex(N); do print -r -- "\\input{$f}"; done > bib/all.tex
python3 merge_notation.py
python3 $SK/notation_index.py . > /dev/null
for i in 1 2 3; do /Library/TeX/texbin/pdflatex -interaction=nonstopmode main.tex > /dev/null 2>&1; done
grep -nE "^! |Overfull|LaTeX Warning: (Reference|Citation|There were undefined)|multiply defined" main.log | head -40
echo "overfull: $(grep -c Overfull main.log)  undefined: $(grep -cE 'LaTeX Warning: (Reference|Citation).*undefined' main.log)  errors: $(grep -c '^! ' main.log)"
python3 $SK/prose_report.py main.log main.pdf | tail -4
python3 $SK/first_use.py . | tail -15
pdfinfo main.pdf 2>/dev/null | grep Pages
