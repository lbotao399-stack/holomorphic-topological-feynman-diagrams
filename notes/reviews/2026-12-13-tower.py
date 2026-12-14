"""Exact independent letter, open-orbit and top-bracket checks."""
from itertools import combinations, product
from math import comb, gcd
import json


def add(v, key, c):
    v[key] = v.get(key, 0) + c
    if not v[key]:
        del v[key]


def rank(columns):
    # Fraction-free elimination of sparse integer columns.
    basis = {}
    for col in columns:
        v = dict(col)
        while v:
            k = min(v)
            if k not in basis:
                basis[k] = v
                break
            a, b = v[k], basis[k][k]
            g = gcd(a, b)
            v = {i:c*(b//g) for i,c in v.items()}
            for i, c in basis[k].items():
                add(v,i,-c*(a//g))
    return len(basis)


def monomials(t,n=5):
    if n==1:
        yield (t,)
        return
    for i in range(t+1):
        for m in monomials(t-i,n-1):
            yield (i,)+m


def diff(m,i):
    return m[:i]+(m[i]-1,)+m[i+1:]


def derivative(one):
    out={}
    for (m,i),c in one.items():
        for r,k in enumerate(m):
            if r!=i and k:
                add(out,(diff(m,r),min(r,i),max(r,i)),c*k*(1 if r<i else -1))
    return out


def contraction(X):
    return {(m,1-i): c*(-1)**i for (m,i),c in X.items() if i<2}


def wedge(F):
    return {(m,9-i-j): c*(-1)**(9-i-j) for (m,i,j),c in F.items() if i>=2}


def vectors(k):
    for m in monomials(k+1):
        for i,j in combinations(range(5),2):
            X={}
            if m[i]:
                add(X,(diff(m,i),j),m[i])
            if m[j]:
                add(X,(diff(m,j),i),-m[j])
            yield X


def forms(k):
    for m in monomials(k+1):
        for i in range(5):
            yield derivative({(m,i):1})


def letters(k):
    V=list(vectors(k))
    F=list(forms(k))
    mapsX=[derivative(contraction(y)) for y in V]
    mapsF=[wedge(y) for y in F]
    assert not any(wedge(y) for y in mapsX)
    assert not any(derivative(contraction(y)) for y in mapsF)
    v=rank(V)
    f=rank(F)
    rx=rank(mapsX)
    rf=rank(mapsF)
    assert v==5*comb(k+4,4)-comb(k+3,4)
    assert f==5*comb(k+5,4)-comb(k+6,4)
    assert v-rx-rf==k+2
    assert f-rf-rank(derivative(contraction(y)) for y in vectors(k+1))==0
    return [v,f,rx,rf]


def exterior_action(A,I):
    out={}
    for l,i in enumerate(I):
        for (r,j),c in A.items():
            if i!=j or r in I[:l]+I[l+1:]:
                continue
            J=I[:l]+(r,)+I[l+1:]
            s=sum(a>b for a,b in combinations(J,2))
            add(out,tuple(sorted(J)), c*(-1)**s)
    return out


def orbit():
    # Infinitesimal stabilizer of e01+e23. Find it directly by elimination.
    matrices=[{(i,j):1} for i,j in product(range(5),repeat=2) if i!=j]
    matrices.extend({(i,i):1,(4,4):-1} for i in range(4))
    basis={}
    stab=[]
    for A in matrices:
        v={}
        for I in ((0,1),(2,3)):
            for i,c in exterior_action(A,I).items():
                add(v,i,c)
        while v:
            k=min(v)
            if k not in basis:
                basis[k]=(v,A)
                break
            B,T=basis[k]
            assert B[k] in (-1,1)
            a=v[k]//B[k]
            for i,c in B.items():
                add(v,i,-a*c)
            for i,c in T.items():
                add(A,i,-a*c)
        else:
            stab.append(A)
    assert len(stab)==14
    dims=[]
    for j in range(6):
        cols=[]
        for I in combinations(range(5),j):
            cols.append({(b,i):c for b,A in enumerate(stab)
                         for i,c in exterior_action(A,I).items()})
        dims.append(len(cols)-rank(cols))
    assert dims==[1,0,1,0,1,1]
    return dims


def brackets(b):
    # Domain consists of the entire bottom wedge and b cubics.
    cols=[]
    for K in combinations(range(5),b):
        labels=[(a,i) for a in (1,2,3) for i in range(a+1)]
        labels.extend((4,k) for k in K)
        col={}
        for i,j in combinations(range(len(labels)),2):
            h,p=labels[i]
            k,q=labels[j]
            c=p*(k-q)-q*(h-p)
            if not c or h+k==2:
                continue
            pair=(h+k-2,p+q-1)
            left=labels[:i]+labels[i+1:j]+labels[j+1:]
            if pair in left:
                continue
            eps=(-1)**(i+j-1+sum(t<pair for t in left))
            add(col,tuple(sorted([pair]+left)),eps*c)
        cols.append(col)
    r=rank(cols)
    assert r==comb(5,b)
    return r


def seven(D):
    # Defect 16 - (2 * length - r) is 2,0 in the middle, incoming.
    # The unmodified wedge uses degrees 1-3 and some quartic Hamiltonians.
    bottom=tuple((i,k-i) for k in (1,2,3) for i in range(k+1))
    extras=tuple((i,k-i) for k in (5,6) for i in range(k+1))
    fourth=tuple((i,4-i) for i in range(5))

    def boundary(words):
        cols=[]
        for w in words:
            col={}
            for i,j in combinations(range(len(w)),2):
                a,b=w[i]
                c,d=w[j]
                val=a*d-b*c
                if not val or a+b+c+d==2:
                    continue
                new=(a+c-1,b+d-1)
                rem=w[:i]+w[i+1:j]+w[j+1:]
                if new in rem:
                    continue
                eps=(-1)**(i+j-1+sum(t<new for t in rem))
                add(col,tuple(sorted(rem+(new,))),val*eps)
            cols.append(col)
        return cols

    def basis(deficit,length):
        # Each missing bottom term costs 4 - total degree.
        for k in range(3):
            for chosen in combinations(bottom+extras,k):
                if sum(abs(4-a-b) for a,b in chosen)!=deficit:
                    continue
                base=set(bottom).symmetric_difference(chosen)
                left=length-len(base)
                if 0<=left<=5:
                    for extra in combinations(fourth,left):
                        w=tuple(sorted(base.union(extra)))
                        if sum(a-b for a,b in w)==0:
                            assert sum(a+b-2 for a,b in w)==2*D-4
                            yield w

    middle=list(basis(2,D+5))
    outgoing=boundary(middle)
    incoming=boundary(basis(0,D+6))
    next_col=dict(zip(middle,outgoing))
    for v in incoming:
        squared={}
        for j,c in v.items():
            for i,a in next_col[j].items():
                add(squared,i,a*c)
        assert not squared
    rin=rank(incoming)
    rout=rank(outgoing)
    assert rin+rout==len(middle)
    return [D,rin,len(middle),rout]


if __name__=="__main__":
    print(json.dumps(dict(stabilizer=orbit(),brackets=[brackets(b) for b in range(6)],
                          letters=[letters(k) for k in range(8)],
                          seven=[seven(D) for D in range(3,12)]),indent=2))
