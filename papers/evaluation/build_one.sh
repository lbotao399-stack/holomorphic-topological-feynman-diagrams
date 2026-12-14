#!/bin/zsh
# Compile one section alone (for section writers): build_one.sh sections/sNN_x.tex
# Output in /private/tmp/evaluation_one/<name>/; reports errors, overfull boxes, prose blocks. Undefined references to other sections are expected.
cd "$(dirname "$0")"
P=$PWD; S=$1; NAME=$(basename $S .tex); W=/private/tmp/evaluation_one/$NAME
mkdir -p $W; cp axiomatic.sty $W/
cat > $W/one.tex <<TEX
\input{$P/preamble}
\begin{document}
\input{$P/$S}
\end{document}
TEX
cd $W; export max_print_line=10000
for i in 1 2; do /Library/TeX/texbin/pdflatex -interaction=nonstopmode one.tex > /dev/null 2>&1; done
grep -nE "^! " one.log | head -20
grep -nE "^! " -A3 one.log | grep -E "^l\.[0-9]+" | head -10
grep -E "Overfull" one.log | head -30
echo "errors: $(grep -c '^! ' one.log)  overfull: $(grep -c Overfull one.log)"
python3 ~/.claude/skills/axiomatic-formula-paper/scripts/prose_report.py one.log one.pdf | tail -6
pdfinfo one.pdf 2>/dev/null | grep Pages; echo "pdf: $W/one.pdf"
