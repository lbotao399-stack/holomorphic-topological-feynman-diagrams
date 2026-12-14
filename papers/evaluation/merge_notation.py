#!/usr/bin/env python3
"""Merge notation/sNN.tsv in section order into notation.tsv; the symbol column is typeset in math mode, so $ signs are removed."""
import glob
rows = []
for f in sorted(glob.glob('notation/s*.tsv')):
    for line in open(f):
        line = line.rstrip('\n')
        if not line.strip() or line.startswith('#'):
            continue
        c = line.split('\t')
        if len(c) >= 2:
            c[1] = c[1].replace('$', '')
        rows.append('\t'.join(c))
open('notation.tsv', 'w').write('\n'.join(rows) + '\n')
syms = [r.split('\t')[1] for r in rows]
dup = sorted({s for s in syms if syms.count(s) > 1})
print('notation rows:', len(rows), ' duplicate symbols:', ' | '.join(dup) if dup else 'none')
