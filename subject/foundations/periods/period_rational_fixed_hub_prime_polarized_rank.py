# Coefficients of the genuine polarized detector at a fixed prime.
from collections import Counter
def prod(a,b):
    c=Counter()
    for x,s in a.items():
        for y,t in b.items(): c[x+y]+=s*t
    return c
def bar(a,b):
    c=prod(a,b)
    c.subtract(prod(b,a))
    return c
U=Counter({"U":1}); V=Counter({"V":1})
S=dict(zip("UUUVV UUVUV UUVVU UUVVV UVUUV UVUVU UVVUU UVVUV UVVVU".split(),(-32,-16,-16,64,16,16,32,-32,-32)))
# Homogeneous cubic in u,v: four distinct v for u=1 determine it,
# and the u=0 test separately checks the pure-v specialization.
for u,v in [(1,-2),(1,0),(1,1),(1,3),(0,1)]:
    A=Counter({"U":u,"V":v})
    L=bar(A,bar(A,bar(bar(A,V),V)))
    assert sum(c*S.get(w,0) for w,c in L.items())==48*u*u*(u-2*v)
print("PASS independent Lie evaluation at univariate determining points")
from itertools import combinations_with_replacement

from functools import lru_cache
@lru_cache(None)
def factors(n):
    out = {}
    for q in range(2,n+1):
        if q*q>n:
            if n>1: out[n]=1
            break
        while n%q==0:
            out[q] = out.get(q,0)+1
            n//=q
        if n==1: break
    return out

def rank(p,l):
    basis = {}
    for j in range(1,(p+1)//2):
        lhs, rhs = factors(p-j), factors(j)
        support = set(lhs)|set(rhs)
        u = {q:lhs.get(q,0)-rhs.get(q,0) for q in support}
        w = {q:lhs.get(q,0)+rhs.get(q,0) for q in support}
        # 3 times the ordinary coefficient divided by its multinomial.
        v = {(a,b,c):(u[a]*u[b]*w[c]+u[a]*w[b]*u[c]+w[a]*u[b]*u[c])%l
             for a,b,c in combinations_with_replacement(sorted(support),3)}
        v = {k:a for k,a in v.items() if a}
        while v:
            k=max(v, key=lambda w: w[::-1])
            if k not in basis:
                inv=pow(v[k],-1,l)
                basis[k]={b:a*inv % l for b,a in v.items()}
                break
            s=v[k]
            for b,a in basis[k].items():
                y=(v.get(b,0)-s*a)%l
                if y: v[b]=y
                else: v.pop(b,None)
    return len(basis)

assert factors(65521)=={65521:1}
primes=[p for p in range(3,2000,2) if list(factors(p))==[p]]
records=[(p,rank(p,65521),(p-1)//2) for p in primes]
exceptions=[t for t in records if t[1]!=t[2]]
print(len(records), records[-1], exceptions)
assert not exceptions
