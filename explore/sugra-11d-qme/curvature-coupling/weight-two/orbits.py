"""Invariant polynomials of determinant weight -2 on positive divergence-free jets."""
from collections import Counter
from itertools import permutations, product
from pathlib import Path
import subprocess
import json
import sys


def sign(p):
    return (-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])


def candidates(q, current):
    # The 5th entry in the second determinant can be the test covector.
    first = tuple(range(5))
    for second in [(0,1,2,3),(0,1,2,5)] if current and q==6 else [tuple(range(5-current))]:
        group = []
        for p in permutations(range(q)):
            a = tuple(p[i] for i in first)
            b = tuple(p[i] for i in second)
            if tuple(sorted(a))==first and tuple(sorted(b))==second:
                group.append((p,sign(p)*sign(a)*sign(b)))
        seen = set()
        for f in product(*([j for j in range(q) if j!=i] for i in range(q))):
            if f in seen:
                continue
            degree = Counter(first+second+f)
            if min(degree[j] for j in range(q))<2:
                continue
            valid = True
            for p,s in group:
                perm = [None]*q
                for i,j in enumerate(f):
                    perm[p[i]] = p[j]
                if tuple(perm)==f and s<0:
                    valid = False
                seen.add(tuple(perm))
            if valid:
                yield first+second+f


def matrix(q,current,prime):
    from flint import nmod_mat
    cols = list(candidates(q,current))
    def profiles(m,s,lo=2):
        if not m:
            if not s: yield ()
            return
        for i in range(lo,s//m+1):
            for p in profiles(m-1,s-i,i): yield (i,)+p
    tests = list(profiles(q+1,q+11-current))
    count = 91 if q==6 else 13
    cases = {}
    lines = []
    for p in tests:
        coeff = list(p)
        for i in range(len(p)):
            for j in range(i+1,len(p)):
                reduced = (p[i]+p[j]-1,)+tuple(x for k,x in enumerate(p) if k not in (i,j))
                coeff.append(cases.setdefault(reduced,len(cases)))
        lines += [coeff]*count
    assert len(cases)<=12
    groups = [[1,*k] for k in cases]+[[0]]*(12-len(cases))
    data = [[prime,q,int(current),len(cols),len(lines)],*cols,*groups,*lines]
    text = '\n'.join(' '.join(map(str,row)) for row in data)+'\n'
    result = subprocess.check_output([sys.argv[1]],input=text.encode()).decode()
    a = nmod_mat([list(map(int,l.split())) for l in result.splitlines()],prime)
    def pivots(m):
        reduced,rank = m.rref()
        return [next(j for j in range(m.ncols()) if reduced[i,j]) for i in range(rank)]

    x = pivots(a.transpose())
    y = pivots(a)
    minor = int(nmod_mat([[a[i,j] for j in y] for i in x],prime).det())
    assert minor and len(y)=={(5,False):7,(5,True):24,(6,True):140}[q,current]
    return dict(vectors=q,current=current,profiles=tests,per_profile=count,
                candidates=len(cols),rank=len(y),rows=x,columns=y,minor=minor)


if __name__=='__main__':
    sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'collaboration/current_complex'))
    from relative_dimensions import dimensions
    current,scalar = dimensions(5,32,7,-2)
    assert current==[0,0,0,0,0,24,164,358] and scalar==[0,0,0,0,0,7,74,280]
    result = dict(current=current,scalar=scalar)
    for p in (251,1009):
        result[p] = [matrix(q,c,p) for q,c in ((5,False),(5,True),(6,True))]
    print(json.dumps(result,indent=1))
