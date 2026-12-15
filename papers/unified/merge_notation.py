#!/usr/bin/env python3
"""Merge notation/sNN.tsv in section order into notation.tsv; the symbol column is typeset in math mode, so $ signs are removed."""
import glob
rows = []
for f in sorted(glob.glob('notation/[sa]*.tsv')):
    for line in open(f):
        line = line.rstrip('\n')
        if not line.strip() or line.startswith('#'):
            continue
        c = line.split('\t')
        if len(c) >= 2:
            c[1] = c[1].replace('$', '')
        rows.append('\t'.join(c))
# order by the page of the printed (last) label, from the previous build's main.aux
import os, re
if os.path.exists('main.aux'):
    page = {m.group(1): int(m.group(2)) for m in re.finditer(r'\\newlabel\{([^}]*)\}\{\{[^}]*\}\{(\d+)\}', open('main.aux').read())}
    key, last = [], 0
    for r in rows:
        lab = r.split('\t')[2].split('|')[-1].strip() if len(r.split('\t')) > 2 else ''
        last = page.get(lab, last); key.append(last)
    rows = [r for _, r in sorted(zip(key, rows), key=lambda kr: kr[0])]
open('notation.tsv', 'w').write('\n'.join(rows) + '\n')
syms = [r.split('\t')[1] for r in rows]
dup = sorted({s for s in syms if syms.count(s) > 1})
print('notation rows:', len(rows), ' duplicate symbols:', ' | '.join(dup) if dup else 'none')
