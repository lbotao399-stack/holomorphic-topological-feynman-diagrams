"""Exact multiplicities and modular seven-wave boundary tests at weight 15."""
from itertools import permutations, product
import json
from math import prod
from random import Random
import subprocess
import sys

P = 1009


def sign(s):
    return (-1)**sum(a>b for i,a in enumerate(s) for b in s[i+1:])


def group(w):
    k = (w+5)//2
    for a in permutations(range(6-w)):
        for b in permutations(range(6-w,6)):
            yield a+b, sign(a)*sign(a+b)**k


def character(s):
    seen = set()
    c = 1
    for i in range(6):
        if i in seen:
            continue
        r = 1
        a = s[i]
        seen.add(i)
        while a != i:
            seen.add(a)
            r += 1
            a = s[a]
        p = list(range(6))
        for _ in range(r):
            p = [s[t] for t in p]
        c *= sum(v==u for u,v in enumerate(p))-2
    return c


def dimension(w):
    actions = list(group(w))
    d,r = divmod(sum(h*character(s) for s,h in actions), len(actions))
    assert not r
    return d


def columns(w):
    actions = list(group(w))
    seen = set()
    for j in product(*[[k for k in range(6) if k != i] for i in range(6)]):
        if j in seen:
            continue
        coeff = {}
        for s,h in actions:
            a = [-1]*6
            for i in range(6):
                a[s[i]] = s[j[i]]
            t = tuple(a)
            seen.add(t)
            coeff[t] = coeff.get(t,0)+h
        if coeff[j]:
            yield [(e,*a) for a,e in coeff.items()]


def idx(i):
    return [int(i==j) for j in range(5)]


def dot(a,b):
    return sum(x*y for x,y in zip(a,b)) % P


def plus(a,b,t=1,z=1):
    return [(t*x+z*y) % P for x,y in zip(a,b)]


def inverse(a):
    a = [p.copy()+idx(i) for i,p in enumerate(a)]
    det = 1
    for i in range(5):
        k = next(k for k in range(i,5) if a[k][i])
        if k != i:
            a[k],a[i] = a[i],a[k]
            det = -det
        t = a[i][i]
        det = det*t % P
        a[i] = [(b*pow(t,-1,P)) % P for b in a[i]]
        for j in range(5):
            if j != i:
                a[j] = plus(a[j],a[i],1,-a[j][i])
    return det, list(zip(*(p[5:] for p in a)))


def encode(w,points,scalar):
    m = [p for p,u in points]
    assert not any(sum(s)%P for s in zip(*m))
    d,r = inverse(m[:5])
    a = [scalar*pow(d,(5+w)//2,P) % P]
    for i,(_,u) in enumerate(points):
        if i < 6-w:
            v = [dot(b,u) for b in m]
        else:
            v = [dot(b,u) for b in r]+[0]
            z = sum(v)-v[i]
            v = [(5*y-z)%P if i!=j else 0 for j,y in enumerate(v)]
        assert not v[i] and not sum(v)%P
        a += v
    return a


def point(w,rng):
    m = [idx(i) for i in range(5)]
    m.append(rng.sample(range(1,P-1),5))
    m.append([(-sum(p[i] for p in m))%P for i in range(5)])
    a = []
    for i,p in enumerate(m):
        u = [rng.randrange(P) for j in range(5)]
        if i < 7-w:
            j = next(k for k in range(5) if p[k])
            u[j] = (u[j]-dot(p,u)*pow(p[j],-1,P))%P
        a.append((p,u))
    return a


def boundary(w,rng):
    a = point(w,rng)
    n = 7-w
    row = []
    for i in range(n):
        p,u = a[i]
        for j in range(i+1,7):
            q,v = a[j]
            z = plus(p,q)
            rest = a[:i]+a[i+1:j]+a[j+1:]
            if j < n:
                f = plus(v,u,dot(q,u),-dot(p,v))
                b = [(z,f)]+rest
                sign = (-1)**(i+j)
            else:
                f = plus(v,p,dot(q,u),dot(v,u))
                b = rest[:n-1]+[(z,f)]+rest[n-1:]
                sign = (-1)**(i+1)
            row.append(encode(w,b,sign))
    return row


def run(w):
    rng = Random(20261213)
    d = dimension(w)
    cols = list(columns(w))
    data = [str(d+8)+' '+str(len(cols))]
    for _ in range(d+8):
        row = boundary(w,rng)
        data.append(str(len(row)))
        data.extend(' '.join(map(str,g)) for g in row)
    for col in cols:
        data.append(str(len(col)))
        data.extend(' '.join(map(str,g)) for g in col)
    rank = int(subprocess.check_output([sys.argv[1]], text=True,
                                       input='\n'.join(data)+'\n'))
    assert rank == d
    return dict(forms=w, dimension=d, columns=len(cols), tests=d+8, rank=rank)


if __name__ == '__main__':
    assert all(P % i for i in range(2,32))
    print(json.dumps(dict(prime=P, rows=[run(w) for w in (1,3,5)]), indent=2))
