"""Exact planar homology vanishing in the degree-seven comparison."""
from collections import Counter
from itertools import combinations
import json


def key(term):
    a,b = term
    return (a+b,a)


def words(length, degree, half):
    # Half the total degree on each variable gives torus weight zero.
    if half < 0 or half > degree:
        return

    def visit(left,total,first,start,out):
        if not left:
            if total == first == 0:
                yield out
            return
        if first < 0 or first > total:
            return
        for d in range(start[0],total//left+1):
            for a in range(start[1] if d == start[0] else 0,d+1):
                after = (d,a+1) if a < d else (d+1,0)
                yield from visit(left-1,total-d,first-a,after,out+((a,d-a),))
    yield from visit(length,degree,half,(1,0),())


def boundary(w):
    values = Counter()
    for i,j in combinations(range(len(w)),2):
        a,b = w[i]
        c,d = w[j]
        scale = a*d-b*c
        new = (a+c-1,b+d-1)
        if not scale or new==(0,0):
            continue
        rest = w[:i]+w[i+1:j]+w[j+1:]
        if new in rest:
            continue
        pos = sum(key(u)<key(new) for u in rest)
        values[rest[:pos]+(new,)+rest[pos:]] += (-1)**(i+j+pos)*scale
    return {k:v for k,v in values.items() if v}


def matrices(length,r):
    deg = 2*length+r
    assert deg % 2 == 0
    return {w:boundary(w) for w in words(length,deg,deg//2)}


def rank(columns,prime):
    pivots = {}
    for v in columns.values():
        row = {i:c%prime for i,c in v.items() if c%prime}
        while row:
            h = min(row)
            if h not in pivots:
                inv = pow(row[h],-1,prime)
                pivots[h] = {i:y*inv%prime for i,y in row.items()}
                break
            c = row[h]
            for i,x in pivots[h].items():
                y = (row.get(i,0)-c*x)%prime
                if y:
                    row[i] = y
                else:
                    row.pop(i,None)
    return len(pivots)


def test(D):
    length = D+5
    r = 2*D-4
    outgoing = matrices(length,r)
    incoming = matrices(length+1,r)
    for col in incoming.values():
        z = Counter()
        for row,s in col.items():
            for k,c in outgoing[row].items():
                z[k] += c*s
        assert not any(z.values())
    a,b = rank(incoming,1009),rank(outgoing,1009)
    assert a+b == len(outgoing)
    return dict(D=D,r=r,length=length,incoming=a,dimension=len(outgoing),outgoing=b)


if __name__ == '__main__':
    print(json.dumps(dict(prime=1009,cases=[test(i) for i in range(3,12)]),indent=2))
