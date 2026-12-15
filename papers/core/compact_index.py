"""Rewrite notation_index.tex (one longtable row per symbol) as a two-column list."""
import re
s = open('notation_index.tex').read()
rows = re.findall(r'^\\notationrow(.*)$', s, re.M)
out = ['\\section*{Index of notation}',
       '{\\footnotesize\\setlength{\\columnsep}{1.5em}\\begin{multicols}{2}\\raggedright',
       '\\newcommand{\\nrow}[3]{\\hangindent=1.2em\\hangafter=1\\noindent$#1$: #2, p.~\\pageref{#3}\\par}']
out += ['\\nrow' + r for r in rows]
out += ['\\end{multicols}}', '']
open('notation_index.tex', 'w').write('\n'.join(out))
print('index rows:', len(rows))
