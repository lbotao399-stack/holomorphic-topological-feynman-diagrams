#!/usr/bin/env python3
"""Exact shift-only positive column rank witnesses at q=9/2 and q=11/2."""
from k5_q15_geometry import enumeration,orbit,INC

from collections import Counter
from hashlib import sha256
import k5_q7 as b

def deficits(a,n):return tuple(sum(a[j] for j in grp)-n for grp in INC)

def build(n):
    up=sorted(a for a in enumeration(n) if min(deficits(a,n))>0)
    ix={a:i for i,a in enumerate(up)}
    lower=sorted(enumeration(n-2))
    labels={};R=set(); raw=0
    for a in lower:
        if min(deficits(a,n-2))<0:continue
        Q=[]
        for C in b.COTREES:
            x=orbit(tuple(y+(i in C) for i,y in enumerate(a)))
            if x in ix:Q.append((C,ix[x]))
        for mark in (None,*range(10)):
            A=Counter(i for C,i in Q if mark is None or mark in C)
            if A:raw+=1
            row=tuple(sorted(A.items()))
            if row and row not in R:
                R.add(row);labels[row]=(a,mark)
    return up,sorted(R,key=lambda r:(len(r),r)),labels,raw

def echelon(rows,p):
    B={};sel=[];prod=1;order=[]
    for i,row in enumerate(rows):
        q={j:c%p for j,c in row if c%p}
        while q:
            j=min(q)
            if j in B:
                a=q.pop(j)
                for k,c in B[j].items():
                    x=(q.get(k,0)-a*c)%p
                    if x:q[k]=x
                    else:q.pop(k,None)
            else:
                raw=q.pop(j);a=pow(raw,-1,p)
                prod=(prod*raw)%p;order.append(j)
                B[j]={k:c*a%p for k,c in q.items()}
                sel.append(i);break
    sign=(-1)**sum(order[i]>x for i in range(len(order)) for x in order[i+1:])
    return B,sel,prod*sign%p


def as_label(a):return ''.join(map(str,a))
def archive(U,R,M,S):
    h=sha256()
    for i in S:
        a,mark=M[R[i]]
        tags=f"{i}\t{as_label(a)}\t{mark}\t"
        h.update((tags+",".join(f"{j}:{c}" for j,c in R[i])+"\n").encode())
    return h.hexdigest()
EXPECTED={9:(123,539,432),11:(833,4323,3870)}
PIN={
 (9,1009):(985,"88a3826993e6bd50fb48efc1581d6af5b54c252591ce0b83db6ef42da9ee2b3d"),
 (9,1013):(118,"88a3826993e6bd50fb48efc1581d6af5b54c252591ce0b83db6ef42da9ee2b3d"),
 (11,1009):(424,"e7c15484f2ea88a300c364126b1c326852f8caad1ada8e2726f6c58e23c7325d"),
 (11,1013):(517,"e7c15484f2ea88a300c364126b1c326852f8caad1ada8e2726f6c58e23c7325d"),
}
UPPER={
 9:"41ce2048f77986802a507ac3d43eea3bff6172e017df1ba168a2aeed337eb977",
 11:"529cb459fc73e8de7a7f8e6084cf8b9f03c3959d8a3689fd5de733ccf7a999fe",
}
for n,(cols,total,unique) in EXPECTED.items():
    U,R,M,raw=build(n)
    assert (len(U),raw,len(R))==(cols,total,unique)
    h=sha256(('\n'.join(as_label(a) for a in U)+'\n').encode()).hexdigest()
    assert h==UPPER[n]
    print("shape",n,len(U),raw,len(R),"upper_sha",h,flush=True)
    for p in (1009,1013):
        E,S,d=echelon(R,p)
        assert len(E)==len(U) and d!=0
        digest=archive(U,R,M,S)
        assert (d,digest)==PIN[(n,p)]
        print("certificate",n,p,len(S),"width",max(map(len,E.values()))+1,"det",d,"basis_sha",digest,flush=True)
        if n==9 and p==1009:
            from sympy.polys.domains import ZZ
            from sympy.polys.matrices import DomainMatrix
            exact=DomainMatrix({i:dict(R[j]) for i,j in enumerate(S)},(len(U),len(U)),ZZ).det()
            assert exact==4924686192529637376000
            print("integer determinant",exact,flush=True)
