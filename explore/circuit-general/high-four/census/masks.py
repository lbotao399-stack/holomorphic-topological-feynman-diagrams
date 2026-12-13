"""All support sets allowing a nonzero graph form, modulo graph automorphisms."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json
import sys
from enumerate_four import census,require,skeletons


def masks(g):
    """Yield (supported vertices, stabilizer order) for each minimal binary representative."""
    degrees,pairs,multiplicity,group,core = skeletons()[g['sk']]
    lengths = iter(g['lengths'])
    row = tuple(tuple(next(lengths) for _ in range(m)) for m in multiplicity)
    actions = [p for p,a in group if tuple(row[j] for j in a)==row]
    remaining = set(range(1<<len(degrees)))
    for mask in range(1<<len(degrees)):
        if mask not in remaining:
            continue
        branch = tuple(i for i in range(len(degrees)) if mask&(1<<i))
        orbit = {sum(1<<p[i] for i in branch) for p in actions}
        require(mask==min(orbit) and orbit<=remaining and g['aut']%len(orbit)==0,'Mask orbit')
        remaining.difference_update(orbit)
        yield branch+g['bivalent'],g['aut']//len(orbit)
    require(not remaining,'Support coverage')


def check(D):
    sizes,cores = Counter(),Counter()
    total = Fraction()
    digest = sha256()
    for g in census(D):
        count = 0
        for row,stabilizer in masks(g):
            count += g['aut']//stabilizer
            sizes[len(row)] += 1
            cores[g['core']] += 1
            digest.update((json.dumps([g['index'],row,stabilizer],separators=(',',':'))+'\n').encode())
        s = 4*D-2-len(g['bivalent'])
        require(count==1<<s,'Total mask count')
        total += Fraction(count,g['aut'])
    return dict(orbits=sum(sizes.values()),mass=str(total),by_size=dict(sorted(sizes.items())),
                by_core=dict(sorted(cores.items())),sha256=digest.hexdigest())


if __name__=='__main__':
    path = Path(__file__).with_suffix('.json')
    text = json.dumps({str(d):check(d) for d in (4,5)},indent=2)+'\n'
    if sys.argv[1:]==['--write']:
        path.write_text(text)
    else:
        require(text==path.read_text(),'Support certificate')
    print(text,end='')
