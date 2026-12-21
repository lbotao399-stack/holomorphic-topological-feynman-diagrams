"""Exact rational replay of the actual 18-loop finite phase gates."""
from collections import defaultdict
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import json
import sys

A=json.loads(Path(sys.argv[1]).read_text())
assert A['r']==5 and A['normalization']=='10^28 r^-7 Q(r,rz,0)'
C=[{k:F(x) for k,x in row.items()} for row in A['rows']]
I={k:tuple(map(F,v)) for k,v in A['outwardPrimitiveIntervals'].items()}
assert C[0]=={'J':F(1),'T1':-F(4824,15625)}
assert [p.get('T1',0) for p in C]==[-F(4824,15625),F(24,15625),0,0,0,0,0,0]

def enclosure(lin):
    bounds=[sorted((v*a,v*b)) for k,v in lin.items() for a,b in [I[k]]]
    return tuple(map(sum,zip(*bounds))) if bounds else (F(0),F(0))
def linear_sum(pairs):
    out=defaultdict(F)
    for w,q in pairs:
        for key,val in q.items():
            out[key]+=w*val
    return out

# Generating function ( (exp(t/5)-1)/(t/5) )^10 through degree seven.
M=[F(1)]+[F(0)]*7
for _ in range(10):
    M=[sum(M[j]/F(5**(k-j)*factorial(k-j+1)) for j in range(k+1)) for k in range(8)]
M=[v*factorial(k) for k,v in enumerate(M)]
assert M[0]==M[1]==1 and M[2]==F(31,30)

def terms(wd=0,yd=0,pure=False,axis=False,inv=None):
    for k,row in enumerate(C):
        for b in range(k+1):
            a=k-b
            if a<wd or b<yd or (pure and b) or (axis and a!=wd):
                continue
            m=F(factorial(k),factorial(a-wd)*factorial(b-yd))*M[b]
            i,j=a-wd,b-yd
            if inv=='y':j=6-j
            if inv=='w':i=6-i
            yield i,j,m,row
def value(w,y):
    return enclosure(linear_sum((m*w**i*y**j,p) for i,j,m,p in terms()))

# Shift/scale power coefficients into the unit cube, then convert to Bernstein.
def monom(i,n,j,l,u):
    return sum(F(comb(i,k)*comb(j,k),comb(n,k))*l**(i-k)*(u-l)**k for k in range(min(i,j)+1))
def check(name,term,w,y,sign=1):
    term=list(term)
    dw=max(i for i,j,m,p in term)
    dy=max(j for i,j,m,p in term)
    result=[]
    for r in range(dw+1):
        for s in range(dy+1):
            p=linear_sum((sign*m*monom(i,dw,r,*w)*monom(j,dy,s,*y),p) for i,j,m,p in term)
            result.append(enclosure(p)[0])
    assert result and min(result)>0,(name,min(result))
    print(name,len(result),float(min(result)))

d,e,h=F(1,250),F(21,4),F(6)
Z=(F(0),F(0))
check('low pure derivative',terms(wd=1,pure=True),(0,3*d),Z)
check('low axis derivative',terms(yd=1,axis=True),Z,(0,d))
check('high small-w derivative',terms(wd=1,inv='y'),(0,d),(0,1/e),-1)
check('high small-y derivative',terms(yd=1,inv='y'),(0,d),(0,1/e),-1)
check('upper pure derivative',terms(wd=1,pure=True,inv='w'),(0,1/h),Z,-1)
edges=[d,F(1,2),F(2),F(4)]
for l,u in zip(edges,edges[1:]+[h]):
    check('pure middle',terms(pure=True),(l,u),Z)
for l,u in zip(edges,edges[1:]+[e]):
    check('heated middle',terms(),(0,d),(l,u))
for w,y,s in [(0,0,-1),(d,0,1),(7,0,-1),(0,d,1),(0,e,1),(0,7,-1)]:
    assert min(s*q for q in value(F(w),F(y)))>0
# Use slightly wider decimal witnesses than the primary exact-digit report.
tests=[
    ('g_first','0.17287038330','0.18060123516',lambda g:value(F(0),1/g),-1),
    ('g_second','291.79981521','514.86989416',lambda g:value(F(0),1/g),1),
    ('xi(g=1)','27.31680404','28.77430176',lambda x:value(x/5,F(1)),1),
]
for name,l,u,fn,s in tests:
    assert min(s*q for q in fn(F(l)))>0 and max(s*q for q in fn(F(u)))<0,name
    print(name,l,u,'directed endpoints PASS')
