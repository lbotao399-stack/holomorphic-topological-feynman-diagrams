from fractions import Fraction as F
from math import comb
from collections import Counter

def ch(z):return (z+1/z)/2
def scores(p,q):
    m=[F(1),p,p*q]
    rows=[]
    for i,j,k in [(0,1,2),(1,0,2),(2,0,1)]:
        r=m[k]/m[j]; X=m[i]**2/(m[j]*m[k])
        rows.append(ch(r**3)-ch(X)*ch(r*r))
    return rows

def shift1(coeff):return [sum(c*comb(k,j) for k,c in enumerate(coeff) if k>=j) for j in range(len(coeff))]

for poly in [
    [-2,-1,18,-10,-12,23], # R4-2z^2 R5
    [3,-1,0,-4,-1,-1,8],  # G1(p)/(p-1)
    [-2,-2,-4,-1,3,12],   # G2(p)/(p-1)
    [-1,2,2,-6,7],
    [-1,9,16,-16,5,43],
    [2,3,-7,-1,19],
]:
    assert min(shift1(poly))>0

def add(a,b):return a[0]+b[0],a[1]+b[1]
def scale(a,h):return a[0]*h,a[1]*h
def sub(a,b):return add(a,scale(b,-1))
m=[(0,0),(1,0),(1,1)]
def score_poly(i,j,k):
    r=sub(m[k],m[j]); x=sub(scale(m[i],2),add(m[j],m[k])); out=Counter()
    for s in (-1,1):
        out[scale(r,3*s)]+=2
        for t in (-1,1):
            out[add(scale(x,s),scale(r,2*t))]-=1
    return out
u1=score_poly(0,1,2);u3=score_poly(2,0,1)
P=Counter()
for U,e in [(u1,(0,1)),(u3,(1,0))]:
    for ij,c in U.items():
        for s in (-1,1):
            P[add(add((4,4),ij),scale(e,s))]-=c
for p in map(F,['1','9/8','5/4','7/5','3/2']):
    z=p*p; shift=[F(0)]*9
    for (i,j),c in P.items():
        assert min(i,j)>=0
        for h in range(j+1):shift[h]+=c*comb(j,h)*p**(i+j-h)
    chk=[
        2*p**2*(p-1)**2*(p+1)**2*(z+1)**2*(z*z-z+1),
        2*p*(z-1)*(z+1)*(7*z**4-6*z**3+2*z*z+2*z-1),
        (z-1)*(43*z**5+5*z**4-16*z**3+16*z*z+9*z-1),
        4*p*(z-1)*(19*z**4-z**3-7*z*z+3*z+2),
        85*z**5-112*z**4-16*z**3+30*z*z-z-2,
        2*p**3*(31*z**3-50*z*z-3*z+6),
        z*(29*z**3-54*z*z-z+2),
        8*p**5*(z-2),p**4*(z-2),
    ]
    assert shift==chk
for p,lo,hi in [('9/8','2','5/2'),('5/4','3','4'),('4/3','5','6')]:
    p,lo,hi=map(F,[p,lo,hi])
    def Q(q):
        a,b,c=scores(p,q)
        return a*ch(q)+c*ch(p)
    assert Q(lo)<0<Q(hi)
    a,b,c=scores(p,hi); assert a+c<0
print('exact weighted triangle threshold brackets and coefficient checks passed')
