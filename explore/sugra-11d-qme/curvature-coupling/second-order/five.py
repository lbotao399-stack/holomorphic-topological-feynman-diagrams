"""Characters and four relative support arrows at principal weight five."""

from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from math import comb
import json


def partition(n, least=1):
    if n == 0:
        yield ()
    for a in range(least, n+1):
        for v in partition(n-a, a):
            yield (a,)+v


def compositions(n, k):
    if k == 1:
        yield (n,)
    else:
        for i in range(n+1):
            for p in compositions(n-i, k-1):
                yield (i,)+p


def sign(p):
    return (-1)**sum(i > j for h,i in enumerate(p) for j in p[h+1:])


@cache
def adams(t, j):
    # t=-2: the dual of the ten constant coordinates, t=-1: translations.
    # Positive t equals principal weight plus one for a positive jet.
    c = Counter()
    if t < 0:
        for indices in combinations(range(5), -t):
            c[tuple(-j*(i in indices) for i in range(5))] += 1
    else:
        odd = t % 2
        for p in compositions(t//2+1, 5):
            for i in range(5):
                c[tuple(j*(a+(1-2*odd)*(i==k)) for k,a in enumerate(p))] += 1
        for p in compositions(t//2+2-2*odd, 5):
            c[tuple(j*a for a in p)] -= 1
    return [(w,z*(-1)**((t%2)*(j-1))) for w,z in c.items() if z]


@cache
def multiplicity(parts, weight):
    if not parts:
        return int(not any(weight))
    t = min(set(parts), key=lambda x: (parts.count(x),-x))
    n = parts.count(t)
    rest = list(parts)
    total = 0
    for j in range(1,n+1):
        rest.remove(t)
        for u,c in adams(t,j):
            w = tuple(sorted(a-b for a,b in zip(weight,u)))
            total += c*multiplicity(tuple(rest),w)
    assert total >= 0 and total % n == 0
    return total//n


def dimension(parts):
    s = sum((t if t<0 else t//2+2*(1-t%2)) for t in parts)
    assert s % 5 == 0
    d = Counter()
    for p in permutations(range(5)):
        d[tuple(sorted(s//5+p[i]-i for i in range(5)))] += sign(p)
    return sum(z*multiplicity(parts,w) for w,z in d.items() if z)


def profiles():
    rows, counts = [], Counter()
    for n in range(3,6):
        for b in range(2*n-5+1):
            for parts in partition(2*n-5-b):
                jets = tuple(a+1 for a in parts)
                q = n + len(parts) - 10 - b
                d = dimension((-2,)*b+(-1,)*n+jets)
                rows.append((q,n,b,jets,d))
                counts[q] += d
    assert +counts == Counter({-8:1,-7:1,-5:1,-4:2,-3:1,-1:1,0:1})
    return sorted(rows)


def planar():
    rows = []
    for t in range(3):
        for p in partition(2+t):
            jets = (1,)*t+tuple(a+2 for a in p)
            weights = Counter({0:1})
            for n in sorted(set(jets)):
                old, weights = weights, Counter()
                for w in combinations(range(-n,n+1,2), jets.count(n)):
                    for h,c in old.items():
                        weights[h+sum(w)] += c
            rows.append([jets,weights[0],weights[2],weights[0]-weights[2]])
    assert [a for a,_,_,d in rows if d] == [(3,3),(1,3,4),(1,1,3,3,3,3),(1,1,3,3,4)]

    # Monomial (a,b) is p^a q^b. Normalize <p^n,q^n> = 1.
    def poisson(x,y):
        a,b = x
        c,d = y
        return a*d-b*c, (a+c-1,b+d-1)

    from fractions import Fraction

    def exact_pair(x,y):
        a,b = x
        return Fraction((-1)**b,comb(a+b,b)) if y == (b,a) else 0

    j, z = poisson((1,0),(0,4))
    first = j*exact_pair((3,0), z)
    third = [(3,0),(2,1),(1,2),(0,3)]
    last = 0
    for i,j in combinations(range(4),2):
        rest = [third[h] for h in range(4) if h not in (i,j)]
        u,x = poisson(third[i],third[j])
        v,y = poisson(*rest)
        last += (-1)**(i+j+1)*u*v*exact_pair(x,y)
    assert (first,last) == (4,45)
    return dict(profiles=rows, bracket_tests=[int(first),int(last)])


def epsilon(*p):
    return sign(p) if len(set(p)) == len(p) else 0


def skew(ij):
    return {(u,v):z for i,j in ij for u,v,z in [(i,j,1),(j,i,-1)]}


def forms(ij):
    # z_i dz_i wedge dz_j
    return {(i,u,v):z for i,j in ij for u,v,z in [(i,j,1),(j,i,-1)]}


def quadratic(f):
    result = Counter()
    for (a,i,j),x in f.items():
        for (b,k,l),y in f.items():
            if i<j and k<l:
                for r in range(1,6):
                    result[r,a,b] += x*y*epsilon(r,i,j,k,l)
    return {key:z for key,z in result.items() if z}


def arrows():
    # Translation order 1..4. The transport arrow uses d/dF0 -> -C.
    c = skew([(4,5)])
    f = forms([(4,5)])
    out = []
    for s in permutations(range(1,5)):
        for (a,b),x in c.items():
            if a>b:
                continue
            for (i,j),y in c.items():
                if i<j:
                    out.append(sign(s)*epsilon(*s[1:],a,b)*x*y*f.get((s[0],i,j),0))
    assert sum(out)%6 == 0
    first = sum(out)//6

    c = skew([(1,2),(3,4)])
    f = forms([(1,2),(3,2),(4,5)])
    second = sum(x*y*c.get((a,p),0)*c.get((b,q),0)
                 for (i,a,b),x in quadratic(f).items()
                 for (p,k,q),y in f.items() if i==k)

    c = skew([(1,5)])
    f = forms([(1,2),(3,4)])
    x2 = {(3,5,5):1}
    third = 2*sum(x*y*c.get((a,b),0)
                  for (i,a,j),x in quadratic(f).items()
                  for (k,b,l),y in x2.items() if j==k and i==l)

    f = forms([(i,i%5+1) for i in range(1,6)])
    last = 0
    for (i,a,b),x in quadratic(f).items():
        for ((g,c,d),y),((e,h,j),z),((r,k,l),t) in product(f.items(),repeat=3):
            if j == i:
                last += x*y*z*t*epsilon(a,c,d,e,r)*epsilon(b,g,h,k,l)
    assert [first, second, third, last] == [-1,-1,2,-60]
    return [first,second,third,last]


if __name__ == '__main__':
    print(json.dumps(dict(
        planar=planar(),
        support_columns=['q','translations','b','jet_degrees','multiplicity'],
        support=profiles(),
        support_tests=arrows()
    ),indent=2))
