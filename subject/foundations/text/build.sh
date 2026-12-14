#!/bin/zsh
# Build the axiomatic edition: three pdflatex passes, then the prose check of the axiomatic-formula-paper skill.
cd "$(dirname "$0")"
export max_print_line=10000
for i in 1 2 3; do /Library/TeX/texbin/pdflatex -interaction=nonstopmode main.tex > /dev/null 2>&1; done
grep -nE "^! |Overfull|LaTeX Warning: (Reference|Citation|There were undefined)|multiply defined" main.log | head -40
python3 ~/.claude/skills/axiomatic-formula-paper/scripts/prose_report.py main.log main.pdf | tail -3
pdfinfo main.pdf 2>/dev/null | grep Pages
