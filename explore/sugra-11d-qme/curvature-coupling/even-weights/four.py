"""Complete degree-four, two-potential test on five conserving waves."""
from itertools import product
import json
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from completion import dot, total, vector_differential, volume


def tensor(vectors,potentials,second):
    (p,u),(q,v) = vectors
    (r,c),(s,h) = potentials
    k = tuple(a-b for a,b in zip(r,s))
    a,b = (k,k) if second else (q,p)
    return volume(p,q,r,c,h) * dot(a,u) * dot(b,v)


def rows():
    e = [tuple(int(i==j) for i in range(5)) for j in range(5)]
    for labels in product(range(5),repeat=5):
        if any(i==j for i,j in enumerate(labels[:3])):
            continue
        waves = list(zip(e[:4]+[(-1,)*5], [e[i] for i in labels]))
        row = [vector_differential(lambda v,f:tensor(v,f,b),waves[:3],waves[3:])
               for b in range(2)]
        yield labels,row


if __name__=='__main__':
    tests = list(rows())
    sample = {}
    for labels,pair in tests:
        value = tuple(sum(x) for x in pair)
        if any(value):
            sample.setdefault(str(value),[labels,pair])
    print(json.dumps(dict(tests=len(tests),rows=sample),indent=1))
