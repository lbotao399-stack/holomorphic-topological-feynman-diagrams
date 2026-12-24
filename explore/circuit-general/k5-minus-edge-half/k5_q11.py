"""Exact K5 closure at q=11/2 using rational reconstruction with residual proof."""
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction as F
from io import StringIO
from itertools import product
from math import gcd,isqrt
import sys

import k5_q7 as base
import k5_q9 as third
from boundary import K5

q=F(11,2)


def comps(n,s,hi,tail=()):
    if not n:
        if not s:
            yield tail
        return
    for a in range(max(1,s-(n-1)*hi),min(hi,s-(n-1))+1):
        yield from comps(n-1,s-a,hi,tail+(a,))


def choose():
    tests=base.rules(K5)
    seen=set()
    reps={}
    for a in comps(10,33,5):
        if a in seen:
            continue
        o={tuple(a[i] for i in p) for p in base.AUTOS}
        seen.update(o)
        c=min(o)
        if base.conv(c,q,tests):
            reps[c]=len(o)
    assert (len(reps),sum(reps.values()))==(3947,437500)
    return reps


def gaussian(rows,n,p,select=True):
    """Primitive pivots over one prime, with two RHS columns."""
    piv={}
    chosen=[]
    for i,(lhs,target) in enumerate(rows):
        row={j:a%p for j,a in lhs.items() if a%p}
        t=[(x.numerator*pow(x.denominator,-1,p))%p for x in target]
        while row:
            j=min(row)
            a=row[j]
            if j not in piv:
                inv=pow(a,-1,p)
                piv[j]=({k:b*inv%p for k,b in row.items() if k!=j},
                        tuple(x*inv%p for x in t))
                if select:
                    chosen.append(i)
                break
            data,rhs=piv[j]
            del row[j]
            for k,b in data.items():
                x=(row.get(k,0)-a*b)%p
                if x:
                    row[k]=x
                else:
                    row.pop(k,None)
            t=[(x-a*b)%p for x,b in zip(t,rhs)]
        else:
            assert t==[0,0],(p,i,t)
        if select and len(piv)==n:
            break
    assert set(piv)==set(range(n)),(p,len(piv),n)
    result={}
    for j in range(n-1,-1,-1):
        row,t=piv[j]
        result[j]=tuple((t[k]-sum(c*result[i][k] for i,c in row.items()))%p for k in range(2))
    return result,chosen


def reconstruct(x,m):
    bound=isqrt(m//2)
    r0,r1=m,x
    s0,s1=0,1
    while r1>bound:
        q,r=divmod(r0,r1)
        r0,r1=r1,r
        s0,s1=s1,s0-q*s1
    if s1==0 or abs(s1)>bound or gcd(r1,s1)!=1 or (r1-x*s1)%m:
        return None
    return F(r1,s1)


def main(export=False):
    with redirect_stdout(StringIO()):
        old,lower,_=third.main(return_rows=True)
    reps=choose()
    labels=sorted(reps)
    inverse={a:i for i,a in enumerate(labels)}
    base.q=q
    base.stars.cache_clear()
    print("3947 convergent orbits, 437500 labels",file=sys.stderr)
    known={};coverage=Counter()
    for i,a in enumerate(labels):
        item=base.direct(a)
        if item is None:
            continue
        ctx,value=item
        coverage[ctx[0]]+=1
        known[i]=value
    print("direct counts",coverage,file=sys.stderr)
    assert len(known)==2413
    missing=sorted(set(range(len(reps)))-set(known))
    unknown={j:i for i,j in enumerate(missing)}
    equations=[]
    for a,rr in zip(old,lower):
        cot=tuple((C,inverse[base.orbit(tuple(x+(k in C) for k,x in enumerate(a)))])
                  for C in base.COTREES)
        for mark in (None,*range(10)):
            row=Counter(j for C,j in cot if mark is None or mark in C)
            weight=F(1) if mark is None else a[mark]/(q-1)
            equations.append((row,tuple(x*weight for x in rr)))

    reduced=[]
    for lhs,rhs in equations:
        row={unknown[i]:c for i,c in lhs.items() if i in unknown}
        out=tuple(x-sum(c*known[i][j] for i,c in lhs.items() if i in known)
                  for j,x in enumerate(rhs))
        if not row:
            assert out==(0,0)
            continue
        reduced.append((row,out))
    # Small support first, followed by deterministic sorted row content.
    reduced.sort(key=lambda z:(len(z[0]),sorted(z[0].items())))
    primes=(1000000007,1000000009,998244353,1004535809,2147483647)
    assert all(p>1 and all(p%d for d in range(2,isqrt(p)+1)) for p in primes)
    first,selected=gaussian(reduced,len(missing),primes[0])
    print("full modular rank, selected",len(selected),"unknown rows",file=sys.stderr)
    basis=[reduced[i] for i in selected]
    mod=primes[0]
    solution=None
    for p in primes[1:]:
        residues,_=gaussian(basis,len(missing),p,False)
        inv=pow(mod,-1,p)
        first={i:tuple(x+mod*((y-x)*inv%p) for x,y in zip(first[i],residues[i]))
               for i in first}
        mod*=p
        attempt={i:tuple(reconstruct(x,mod) for x in first[i]) for i in first}
        if any(x is None for t in attempt.values() for x in t):
            continue
        if all(sum(c*attempt[i][j] for i,c in lhs.items())==rhs[j]
               for lhs,rhs in reduced for j in range(2)):
            solution=attempt
            break
    assert solution is not None
    result=dict(known)
    result.update({i:solution[j] for j,i in enumerate(missing)})
    assert all(sum(c*result[i][j] for i,c in lhs.items())==rhs[j]
               for lhs,rhs in equations for j in range(2))
    def atan(x):
        z=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(20))
        return z,z+x**41/41
    h1,h2=atan(F(1,5));k1,k2=atan(F(1,239))
    lo,hi=(16*h1-4*k2)**2,(16*h2-4*k1)**2
    assert all(a+lo*b>0 and a+hi*b>0 for a,b in result.values())
    if export:
        print("lex_edge_indices\tlabelings\tpi5\tpi7")
        for i,a in enumerate(labels):
            print("".join(map(str,a)),reps[a],*map(str,result[i]),sep="\t")
    else:
        print("full rank",len(result),"via",len(missing),"pivots and",len(known),"direct evaluations")
        print("all",len(equations),"shift/marked equations checked exactly on both rational channels")
        print("accepted CRT modulus",mod,"all positivity exact")
    return labels,[result[i] for i in range(len(labels))],reps


if __name__=="__main__":
    main("--tsv" in sys.argv)
