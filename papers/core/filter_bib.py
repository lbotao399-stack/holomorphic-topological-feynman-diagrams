"""Write bibliography_used.tex: the \bibitem entries of bibliography.tex and bib/*.tex cited in main.aux."""
import re, glob
cited = set()
for line in open('main.aux', errors='ignore'):
    for m in re.finditer(r'\\citation\{([^}]*)\}', line):
        cited.update(k.strip() for k in m.group(1).split(','))
src = [open('bibliography.tex').read()] + [open(f).read() for f in sorted(glob.glob('bib/[sa][0-9]*.tex'))]
items = []
for s in src:
    for chunk in re.split(r'(?=\\bibitem\{)', s):
        m = re.match(r'\\bibitem\{([^}]*)\}', chunk)
        if not m:
            continue
        body = chunk.split('\\IfFileExists')[0].split('\\end{thebibliography}')[0].rstrip()
        if m.group(1) in cited and m.group(1) not in [k for k, _ in items]:
            items.append((m.group(1), body))
open('bibliography_used.tex', 'w').write('\\begin{thebibliography}{99}\\small\n' + '\n'.join(b for _, b in items) + '\n\\end{thebibliography}\n')
print('bibliography: %d cited, %d items' % (len(cited), len(items)))
