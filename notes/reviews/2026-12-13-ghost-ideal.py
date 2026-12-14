"""Independent positive-ghost tests and standard monomial count."""
import json
import sys
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations_with_replacement
from math import comb, factorial
from pathlib import Path
from flint import fmpq, fmpz_poly

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'explore/physics/3d-induced-level'))
from derivatives import B, X, Y, G, q0, q2, odd


@cache
def strict(J, least=1):
    if J==0:
        return ((),)
    return tuple((i,)+tail for i in range(least,J+1)
                 for tail in strict(J-i,i+1))


def compositions(J,r):
    if r==1:
        yield (J,)
        return
    for a in range(J+1):
        for v in compositions(J-a,r-1):
            yield (a,)+v


def triples(j):
    out = {}
    for a in range(1, j//3+2):
        for b in range(a+1, (6+j-a+1)//2):
            c = 6+j-a-b
            num = factorial(j)*(b-a)*(c-a)*(c-b)
            den = factorial(a-1)*factorial(b-1)*factorial(c-1)
            assert num%den == 0
            out[a,b,c] = num//den
    return out


def straight(J):
    rank = Counter()
    dim = Counter()
    for w in strict(J):
        dim[len(w)] += 1
        if any(b-a<=3 for a,b in zip(w,w[2:])):
            rank[len(w)] += 1
    return dim,rank


def order(w):
    return sum(i*i for i in w),w


def straightening(max_spin):
    # Reduce every ideal generator times every spectator against the
    # straightening substitutions, retaining the unreduced signs.
    @cache
    def image(j):
        return triples(j)

    @cache
    def reduction(w):
        i = next((i for i in range(len(w)-2) if w[i+2]-w[i]<=3),None)
        if i is None:
            return {w:fmpq(1)}
        q=w[i:i+3]
        p=prodword(sum(q)-6,w[:i]+w[i+3:])
        c=p.pop(w)
        assert all(order(v)[0]>order(w)[0] for v in p)
        wout=normal(p)
        return {v:-a/c for v,a in wout.items()}

    def normal(p):
        out=defaultdict(fmpq)
        for w,c in p.items():
            for v,d in reduction(w).items():
                out[v]+=c*d
        return {v:a for v,a in out.items() if a}

    def prodword(j,v):
        out={}
        for q,c in image(j).items():
            if not set(q).intersection(v):
                sign=(-1)**sum(i>k for i in q for k in v)
                out[tuple(sorted(q+v))]=sign*c
        return out

    rows=[]
    for J in range(6,max_spin+1):
        products = 0
        for j in range(J-5):
            for v in strict(J-j-6):
                assert not normal(prodword(j,v))
                products+=1
        dim,rank=straight(J)
        rows.append([J,products,sum(dim.values()),sum(rank.values())])
    return rows


def characters(max_ghosts):
    t = fmpz_poly([0,1])
    one = t**0
    zero = fmpz_poly()
    den = [one]
    abc = (zero,zero,one)
    out=[]
    for n in range(1,max_ghosts+1):
        den.append(den[-1]*(one-t**n))
        if n>1:
            a,b,c = abc
            x=t**(n-1)
            abc=((one-x)*c,x*(one-x)*(b+c),x*x*(a+b+c))
        f=sum(abc,zero)
        rhs=zero
        for m in range(n//2+1):
            s=n-2*m
            p,r=divmod(den[-1],den[m]*den[s])
            assert not r
            rhs+=t**(2*m*(m-1)+2*m*s+s*(s-1))*p
        assert f==rhs
        delta=(n-1)**2//2
        assert f.degree()>=delta and f[delta] and all(not f[i] for i in range(delta))
        out.append([n,n*(n+1)//2+delta,int(f[delta]),f.degree()])
    return out


def cochains(J):
    # Two dual letters and neutral flavour fix the matter counts.
    base = defaultdict(set)
    for ghost_order in range(J-1):
        for slots in strict(ghost_order):
            c=tuple(map(G,slots))
            for size in range(3):
                R=size+len(slots)
                if (J==15 and R<4) or R<3 or (R+1)*(R+2)>2*J:
                    continue
                for species in combinations_with_replacement(range(2),size):
                    for ds in compositions(J-2-ghost_order,size+2):
                        w=tuple(map(B,ds[:2-size]))+c
                        for i,h in enumerate(species):
                            w += (X(h,ds[2-size+i]),Y(h,ds[2+i]))
                        w=tuple(sorted(w))
                        if len({L for L in w if odd(L)})==R:
                            base[R].add(w)
    return base


def cochain_test(J,z):
    q0.cache_clear()
    q2.cache_clear()
    rows=[]
    for r,ws in sorted(cochains(J).items()):
        cols=[]
        for w in sorted(ws):
            D={v:p(z) for v,p in q0(w).items() if p(z)}
            T={v:p(z) for v,p in q2(w).items() if p(z)}
            assert all(all(L[0]=='c' for L in v) for v in T)
            cols.append((D,T))
        nonzero=sum(bool(T) for _,T in cols)
        pivots={}
        for D,T in sorted(cols,key=lambda v:len(v[0])):
            while D:
                row=min(D)
                p=D[row]
                if row not in pivots:
                    pivots[row]=({a:q/p for a,q in D.items()},{a:q/p for a,q in T.items()})
                    break
                for u,left in zip((D,T),pivots[row]):
                    for a,q in left.items():
                        u[a]=u.get(a,0)-p*q
                        if not u[a]:
                            del u[a]
            else:
                assert not T
        rows.append([J,z,r,len(ws),len(pivots),nonzero])
    return rows


if __name__=='__main__':
    result = dict(cochain=[row for J in (10,11,12,15) for z in (1,-1,2) for row in cochain_test(J,z)],
                  products=straightening(38),characters=characters(60))
    print(json.dumps(result,indent=2))
