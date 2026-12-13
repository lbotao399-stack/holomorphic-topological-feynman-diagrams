"""Nonzero witnesses at the allowed source slots, with all original current components."""
from functools import cache
from hashlib import sha256
from pathlib import Path
import sys
from flint import nmod_mat

from enumerate_four import census,require
sys.path.insert(0,str(Path(__file__).resolve().parents[4]/'code'))
from htk.graph import Graph

PRIME = 1000000007


@cache
def frame(D,size,seed=0):
    """Balanced integer source rows in order of increasing supported vertex."""
    rows = tuple(tuple(1+int.from_bytes(sha256(f'{seed}/{D}/{size}/{i}/{j}'.encode()).digest()[:4],
                                        'big')%1009 for j in range(D)) for i in range(size-1))
    last = tuple(-sum(col) for col in zip(*rows))
    require(nmod_mat(rows,PRIME).rank()==D,'Full source rank')
    return rows+(last,)


def sources(D,support,seed=0):
    """Return one row for each original vertex, including exact zero rows."""
    specified = dict(zip(support,frame(D,len(support),seed),strict=True))
    return tuple(specified.get(v,(0,)*D) for v in range(4*D-2))


def point(D,g,seed=0):
    """Positive times and the inverse stacked matrix in the original edge order."""
    graph = Graph(4*D-2,g['edges'])
    C = graph.fundamental_cycles()
    times = tuple((1<<i)+seed for i in range(graph.ne))
    equations = list(zip(*graph.incidence()))+[tuple(x*y for x,y in zip(row,times)) for row in C]
    mat = nmod_mat(equations,PRIME)
    if not mat.det():
        return None
    return times,C,mat.inv()


def determinant(D,support,chart,seed=0):
    times,C,inverse = chart
    rhs = nmod_mat(sources(D,support,seed)[:-1]+((0,)*D,)*4,PRIME)
    currents = (inverse*rhs).tolist()
    columns = [[int(y) for y in col] for col in zip(*currents)]
    jac = nmod_mat([[x*y for x,y in zip(c[:-1],col)] for col in columns for c in C],PRIME)
    return int(jac.det()),sum(col.count(0) for col in columns)


def supports(g):
    yield g['bivalent']
    for root in g['roots']:
        if root['degree']>2:
            yield root['support']


if __name__=='__main__':
    from collections import Counter
    for D in (4,5):
        count = Counter()
        for g in census(D):
            chart = point(D,g)
            if chart is None:
                count['singular'] += 1
                continue
            for support in supports(g):
                value,nzero = determinant(D,support,chart)
                count['systems'] += 1
                if not value or nzero:
                    count[bool(value),nzero] += 1
                    if count[bool(value),nzero]<4:
                        print(D,g['index'],g['core'],support,value,nzero,flush=True)
        print(D,count,flush=True)
