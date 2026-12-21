"""Independent signed tensor-Bernstein replay for the measured joint jets."""
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb,factorial
from pathlib import Path
import json,sys
A=json.loads(Path(sys.argv[1]).read_text())
assert A['r_min']==45 and A['normalization']=='10^28 r^-7 Q(r,rz,0)'
C=[[{k:F(x) for k,x in p.items()} for p in r] for r in A['rows']]
I={k:tuple(map(F,q)) for k,q in A['outwardPrimitiveIntervals'].items()}
assert C[0][2]=={'T0':F(1)} and C[1][2]=={'T1':F(1)}
for k in range(8):
    name=f'perturb{k}'
    I[name]=(-F(1,10**6),F(1,10**6))
    C[k][0][name]=F(1)
def combine(pairs):
    L=defaultdict(F)
    for a,b in pairs:
        if a:
            for k,v in b.items():L[k]+=a*v
    return L
def bounds(L):
    x=[sorted((v*a,v*b)) for k,v in L.items() for a,b in [I[k]]]
    return tuple(map(sum,zip(*x))) if x else (F(0),F(0))

@cache
def bern(k,n,i,l,h):
    return sum(F(comb(k,j)*comb(i,j),comb(n,j))*l**(k-j)*(h-l)**j for j in range(min(k,i)+1))
T=(F(0),F(1,45))
def rad(coef,i):
    return combine((bern(k,7,i,*T),q) for k,q in enumerate(coef))
controls=[[rad(C[k],i) for k in range(8)] for i in range(8)]
assert min(-bounds(c[0])[1] for c in controls)>0
tail=sum(max(abs(x) for co in controls for x in bounds(co[k]))*F(6)**(k-7) for k in range(2,7))
for c,a,b in product(controls,(-1,1),(-1,1)):
    assert bounds(combine([(-F(1),c[7]),(a*F(6)**-7,c[0]),(b*F(6)**-6,c[1])]))[0]>tail

mu={0:{0:F(1)},2:{1:F(1,6)},4:{2:F(1,12),3:-F(1,60)},6:{3:F(5,72),4:-F(1,24),5:F(1,126)}}
def table(d,which):
    D={}
    for k in range(d,8):
        for j in range(k-d+1):
            m=dict(mu.get(j,{}))
            if which=='y':
                for g,x in mu.get(j+1,{}).items():m[g]=m.get(g,0)+x
            p=F(factorial(k),factorial(k-d))*comb(k-d,j)
            vals=[defaultdict(F) for t in range(8)]
            for u,L in enumerate(C[k]):
                for v,coef in m.items():
                    assert u+v<=7 or not L
                    if u+v>7:continue
                    for a in range(8):
                        z=p*coef*bern(u+v,7,a,*T)
                        if z:
                            for key,x in L.items():vals[a][key]+=x*z
            if m:D[k-d,j]=vals
    return D
def sign(h0,h1,d,which,sg):
    h0,h1=F(h0),F(h1); note=table(d,which)
    jdeg=max(j for k,j in note)
    u,v=7-d,jdeg
    return min(sg*bounds(combine((bern(k,u,b,h0,h1)*bern(j,v,c,F(0),F(1)),L[a]) for (k,j),L in note.items()))[i]
               for a,b,c,i in product(range(8),range(u+1),range(v+1),range(2)))
regions=[(0,'0.009',1,1),('0.009','0.1',0,1),('0.1','1',0,1),('1','2.5',0,1),('2.5','3.6',0,1),
         ('3.6','4.3',1,-1),('4.3','5',0,-1),('5','6',0,-1)]
margins=[]
for l,u,d,s in regions:
    for w in ('w','y') if d else ('w',):
        v=sign(l,u,d,w,s)
        assert v>0,(l,u,d,w,v)
        margins.append(v)
assert min(margins)>0
print('Independent exact replay PASS: all r >= 45, both full physical derivatives and global tail')
print('Minimum finite tube control:',float(min(margins)))

def raw_moment(j):
    out=defaultdict(F)
    for k in range(j+1):
        for v,c in mu.get(k,{}).items():out[v]+=comb(j,k)*c
    return out
raw=[raw_moment(j) for j in range(8)]

def rawterms(d0=0,d1=0,pure=False,inv=None):
    for k,P in enumerate(C):
        for j in range(k+1):
            i=k-j
            if (pure and j) or i<d0 or j<d1:continue
            factor=F(factorial(k),factorial(i-d0)*factorial(j-d1))
            w,y=i-d0,j-d1
            if inv=='w':w=6-w
            if inv=='y':y=6-y
            yield w,y,P,raw[j],factor

def box_sign(terms,R,W,Y,sg):
    terms=list(terms)
    M=max(i for i,j,p,k,x in terms)
    N=max(j for i,j,p,k,x in terms)
    # Collapse degenerate sides to one control; the power mapping is then evaluation.
    def side(n,I):
        l,h=map(F,I)
        if l==h:return [[l**k for k in range(n+1)]]
        return [[bern(k,n,u,l,h) for k in range(n+1)] for u in range(n+1)]
    W=side(M,W);Y=side(N,Y);T=side(7,R)
    vals=[]
    for a in T:
        vals.append([(i,j,combine((coef*x*a[v+k],L) for v,L in enumerate(P) for k,coef in M0.items() if v+k<=7))
                     for i,j,P,M0,x in terms])
        assert all(not L or v+k<=7 for i,j,P,M0,x in terms for v,L in enumerate(P) for k in M0)
    return min(sg*bounds(combine((b[i]*c[j],A) for i,j,A in x))[idx]
               for x,b,c,idx in product(vals,W,Y,range(2)))

blocks=[(1,1,'10.5','16'),(2,2,'7.5','10'),(3,3,'6.25','7.5'),(4,4,'5.75','6.5'),(5,5,'5.25','6'),(6,6,'5','5.5'),(7,7,'4.75','5.25'),(8,9,'4.5','5'),(10,12,'4.375','4.625'),
        (13,17,'4.125','4.375'),(18,21,'4','4.25'),(22,26,'3.875','4.125'),
        (27,33,'3.75','3.875'),(34,41,'3.75','3.75'),(42,44,'3.75','3.75')]
assert {i for a,b,*_ in blocks for i in range(a,b+1)}==set(range(1,45))
for a,b,e,v in blocks:
    e,v=F(e),F(v)
    R=(F(1,b),F(1,a))
    delta=F(1,50); Z=(0,0)
    minima=[]
    def test(n,Q,W,Y,s):
        x=box_sign(Q,R,W,Y,s)
        assert x>0,(a,b,n,x)
        minima.append(x)
    test('origin',rawterms(pure=True),Z,Z,-1)
    test('low pure derivative',rawterms(d0=1,pure=True),(0,3*delta),Z,1)
    test('low edge',rawterms(pure=True),(delta,delta),Z,1)
    E=[delta,F(1,10),F(1)]+[F(j,2) for j in range(3,41) if F(j,2)<v]+[v]
    for l,h in zip(E,E[1:]):test('pure middle',rawterms(pure=True),(l,h),Z,1)
    test('raw tail derivative',rawterms(d0=1,pure=True,inv='w'),(0,1/v),Z,-1)
    # Strict negative reciprocal derivative at zero gives a negative leading coefficient.
    E=[delta,F(1,10),F(1)]+[F(j,4) for j in range(5,65) if F(j,4)<e]+[e]
    for l,h in zip(E,E[1:]):test('small-w central',rawterms(),(0,delta),(l,h),1)
    for j in range(4):
        J=(F(j,4)/e,F(j+1,4)/e)
        test('high G_w',rawterms(d0=1,inv='y'),(0,delta),J,-1)
        test('high G_y',rawterms(d1=1,inv='y'),(0,delta),J,-1)
    # E[X^7]>0 transfers that strict leading sign to the source axis.
    print('finite count block',a,b,'PASS; minimum',float(min(minima)),flush=True)
print('Exhaustive perturbed coverage r >= 1 PASS with certified overlaps and no count gaps')
