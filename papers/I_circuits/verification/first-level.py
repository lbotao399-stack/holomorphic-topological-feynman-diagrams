"""First stable levels by interval arithmetic and independent cotree inequalities."""

from collections import Counter
from functools import cache
from itertools import permutations, product
from json import dumps


@cache
def networks(n):
    if n == 1:
        return ("x",)
    return tuple((mode,f,g) for mode in "sp" for i in range(1,n)
                 for f in networks(i) for g in networks(n-i))


def graph(pair):
    # Expand the two closing edges as actual series and parallel networks.
    edges = []
    labels = [0,1]

    def build(f, i, j):
        if f=="x":
            edges.append((i,j))
        elif f[0]=="s":
            v=len(labels)
            labels.append(v)
            build(f[1],i,v)
            build(f[2],v,j)
        else:
            for t in f[1:]:
                build(t,i,j)

    for f in pair:
        build(f,0,1)
    return edges


def loops(edges):
    # Cycle rank of an edge subset, using disjoint connected sets.
    components=[]
    for e in edges:
        current=set(e)
        for a in list(components):
            if not a.isdisjoint(current):
                components.remove(a)
                current.update(a)
        components.append(current)
    return len(edges)-sum(len(a)-1 for a in components)


def representatives(n):
    # Remove isomorphic cotree configurations only after generating the graphs.
    seen=set()
    positions=tuple(permutations(range(n)))
    for i in range(1,n):
        for u in networks(i):
            for v in networks(n-i):
                edges=graph((u,v))
                h=loops(edges)
                rows=tuple(b for b in product(range(2), repeat=n)
                           if sum(b)==h and not loops([e for e,c in zip(edges,b) if not c]))
                key=min(tuple(sorted(tuple(t[j] for j in p) for t in rows)) for p in positions)
                if key not in seen:
                    seen.add(key)
                    yield (u,v),edges


def interval(pair, q, rho, den):
    def step(f):
        if f=="x":
            a=next(values) or den
            return a,a+(q-1-a)//den*den
        a,b=step(f[1])
        c,d=step(f[2])
        if a>b or c>d:
            return 1,0
        shift=q if f[0]=="p" else 0
        lo=a+c-shift
        hi=b+d-shift
        return max(lo,(lo-1)%den+1),min(hi,q-1-(q-1-hi)%den)
    values=iter(rho)
    a,b=step(pair[0])
    c,d=step(pair[1])
    return a<=b and c<=d and a+c<=q<=b+d and (q-a-c)%den==0


def check(pair,edges,den):
    n=len(edges)
    h=loops(edges)
    # For every proper nonempty edge subset S, strict convergence is
    # sum_{e in S} a_e > q * cycles(S). Work in units of 1/den.
    cuts=[]
    for mask in range(1,2**n-1):
        S=[j for j in range(n) if (mask>>j)&1]
        cycles=loops([edges[j] for j in S])
        if cycles:
            cuts.append((S,cycles))
    found={}
    count=0
    for q in range(1,n*den+1):
        actual=set()
        for a in product(range(1,q),repeat=n-1):
            b=h*q-sum(a)
            if not 0<b<q:
                continue
            word=a+(b,)
            if all(sum(word[i] for i in s)>q*e for s,e in cuts):
                actual.add(tuple(x%den for x in word))
                count+=1
        expected=set()
        for a in product(range(den),repeat=n-1):
            rho=a+((q*h-sum(a))%den,)
            key=q%den,rho
            yes=interval(pair,q,rho,den)
            if yes:
                expected.add(rho)
                found.setdefault(key,q)
            assert yes==(key in found)
        assert actual==expected
    assert len(found)==den**n
    return dict(edges=edges,denominator=den,accepted=count,
                first_numerators=dict(sorted(Counter(found.values()).items())))


if __name__=="__main__":
    rows=[check(pair,edges,d) for n in range(2,7) for pair,edges in representatives(n)
          for d in range(2,4 if n<6 else 3)]
    print(dumps(dict(tests=len(rows),accepted=sum(r["accepted"] for r in rows),
                     classes=sum(sum(r["first_numerators"].values()) for r in rows),
                     rows=rows),indent=2))
