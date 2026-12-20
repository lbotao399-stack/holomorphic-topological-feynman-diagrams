#!/usr/bin/env python3
"""Exact sparse bit-plane shift-only rank witness at q=13/2 over GF(31)."""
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

from math import gcd
def plus(a,b):
    c=0;z=[]
    for x,y in zip(a,b):
        x0=x^y;z.append(x0^c);c=(x&y)|(x0&c)
    for i,x in enumerate(z):
        z[i]=x^c;c=x&c
    mask=z[0]
    for x in z[1:]:mask&=x
    if mask:return tuple(x&~mask for x in z)
    return tuple(z)
def codebit(a):
    return tuple(sum(1<<i for i,c in a if (c%prime)&(1<<k)) for k in range(bits))
def multiples(a):
    v=[zero,a]
    for k in range(2,prime):v.append(plus(v[-1],a))
    return v
def ins(B,a):
    updates=0
    while any(a):
        m=0
        for v in a:m|=v
        bit=m&-m;i=bit.bit_length()-1
        k=sum(1<<j for j,v in enumerate(a) if v&bit)
        if i not in B:
            q=multiples(a)
            idx=pow(k,-1,prime)
            B[i]=(q[idx],)+tuple(q[(-x*idx)%prime] for x in range(1,prime))
            return True,updates
        a=plus(a,B[i][k]);updates+=1
    return False,updates
def dot(a,b):
    return sum((1<<(j+k))*(x&y).bit_count() for j,x in enumerate(a) for k,y in enumerate(b))%prime
def nullcols(B,N):
    free=sorted(set(range(N))-B.keys())
    seq=sorted(B.items(),reverse=True)
    columns=[[0]*bits for j in range(N)]
    for it,f in enumerate(free):
        a=[1<<f]+[0]*(bits-1)
        for j,row in seq:
            v=(-dot(a,row[0]))%prime
            while v:
                bit=v&-v;a[bit.bit_length()-1]|=1<<j;v^=bit
        bit=1<<it
        for k,x in enumerate(a):
            while x:
                y=x&-x;j=y.bit_length()-1;x^=y
                columns[j][k]|=bit
    return [tuple(x) for x in columns],free
def project(r,CC):
    a=zero
    for z,c in r:a=plus(a,CC[z][c%prime])
    return a
def run(R,N,limit=224):
    P={};S=[];work=0
    for i,r in enumerate(R):
        ok,w=ins(P,codebit(r));work+=w
        if ok:S.append(i)
        if len(P)>=N-limit:break
        if work>=6000000:break
    print("prefix",prime,len(P),"index",i,"updates",work,flush=True)
    if N-len(P)>limit*2:return P,S,[],False
    X,free=nullcols(P,N);H={};T=[]
    assert all(X[j]==(1<<i,)+(0,)*(bits-1) for i,j in enumerate(free))
    CX=[multiples(a) for a in X]
    assert all(not any(project(R[j],CX)) for j in S)
    for j,r in enumerate(R[i+1:],i+1):
        b,w=ins(H,project(r,CX))
        if b:T.append(j)
        if len(H)==len(free):break
    print("quotient",len(H),"of",len(free),"last row",j,flush=True)
    return P,S,T,len(H)==len(free)
def divided(R,M):
    D={}
    for r in R:
        g=gcd(*(c for i,c in r))
        A=tuple((i,c//g) for i,c in r)
        D.setdefault(A,(M[r],g))
    RR=sorted(D,key=lambda r:(len(r),r))
    return RR,{r:D[r][0] for r in RR},{r:D[r][1] for r in RR}
n=13;bits=5;prime=2**bits-1;zero=(0,)*bits
for a in range(prime):
    for z in range(prime):
        assert plus(codebit([(0,a)]),codebit([(0,z)]))==codebit([(0,(a+z)%prime)])
U,R,M,raw=build(n)
R,M,G=divided(R,M)
print("normalized",n,len(U),len(R),flush=True)
P,S,T,ok=run(R,len(U))
print("cert",prime,len(S)+len(T),ok,"sha",archive(U,R,M,S+T),"divisions",Counter(G[R[j]] for j in S+T),flush=True)

assert (len(U),raw,len(R),len(S),len(T),ok)==(4086,24211,22644,3862,224,True)
assert archive(U,R,M,S+T)=="b71dd355b51413c483a67d68a114654bcb951f59488fe8a251891c45be338cec"
assert Counter(G[R[j]] for j in S+T)=={1:3918,2:164,3:3,6:1}
