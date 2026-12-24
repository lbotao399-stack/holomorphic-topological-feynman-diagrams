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
        u = dict(factors(p-j))
        for q,v in factors(j).items():
            u[q] = u.get(q,0)-v
        v = {k:u[k[0]]*u[k[1]]*u[k[2]] % l for k in combinations_with_replacement(sorted(u),3)}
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
