#!/usr/bin/env python3
"""Exact paired-star current, Gaussian covariance, and conic identities."""
from fractions import Fraction as F
from itertools import product
from random import Random
import sympy as S

ORDER=9
ZERO=(F(0),)*ORDER
class J:
    def __init__(self,v,g=ZERO):
        self.v=F(v)
        self.g=tuple(g)
    @staticmethod
    def get(a):
        return a if isinstance(a,J) else J(a)
    def __add__(self,b):
        b=J.get(b)
        return J(self.v+b.v,[a+c for a,c in zip(self.g,b.g)])
    __radd__=__add__
    def __neg__(self):
        return J(-self.v,[-a for a in self.g])
    def __sub__(self,b):
        return self+-J.get(b)
    def __rsub__(self,b):
        return J.get(b)+-self
    def __mul__(self,b):
        b=J.get(b)
        return J(self.v*b.v,[self.v*c+b.v*a for a,c in zip(self.g,b.g)])
    __rmul__=__mul__
    def __truediv__(self,b):
        b=J.get(b)
        return J(self.v/b.v,[(a*b.v-self.v*c)/b.v**2 for a,c in zip(self.g,b.g)])
    def __rtruediv__(self,b):
        return J.get(b)/self
    def loggrad(self):
        return [a/self.v for a in self.g]

def formsum(*terms):
    return [sum(v[k]*c for c,v in terms) for k in range(ORDER)]

def matlap(edges,times,n,root):
    labels=[i for i in range(n) if i!=root]
    col=[]
    for a,b in edges:
        col.append([int(i==a)-int(i==b) for i in labels])
    L=S.zeros(n-1)
    for r in range(n-1):
        for c in range(n-1):
            L[r,c]=sum(F(w[r]*w[c],1)/t.v for w,t in zip(col,times))
    return L,labels

def edgeform(verts,t):
    return [(verts[0]-verts[1])*u for u in t.loggrad()]

# Original graph: the two stars, direct AB, and an exterior ear.
# This is a 4-loop admissible graph at H=T=1: all subsets pass the
# 2|V|-3 bound. The same paired formulas are graph-local.
old_edges=[(3,0),(3,1),(3,2),(4,0),(4,1),(4,2),(1,2),(1,5),(5,2)]
new_edges=[(0,1),(0,2),(1,2),(1,5),(5,2)]
root=2
for mask in range(1<<6):
    if mask.bit_count()<2:
        continue
    assert sum((mask>>i&1)*(mask>>j&1) for i,j in old_edges)<=2*mask.bit_count()-3
rng=Random(614884)
Pcount=Gcount=0
for trial in range(32):
    pars=[F(rng.randrange(1,8),8) for _ in range(2)]
    pars+=[F(rng.randrange(1,6),12) for _ in range(2)]
    pars+=[F(rng.randrange(1,8),rng.randrange(1,8)) for _ in range(5)]
    js=[J(v,[int(i==j) for j in range(ORDER)]) for i,v in enumerate(pars)]
    r1,r2,r3,r4,A,B,C,Tac,Tcb=js
    frac=[[r1,r2,r3],[1-r1,1-r2,r4]]
    fs=1-r3-r4
    R=[[t/f for t,f in zip((A,B,C),F_i)] for F_i in frac]
    p=[[x/sum(row) for x in row] for row in R]
    def pairkey(i,j):
        return {(0,1):0,(0,2):1,(1,2):2}[tuple(sorted((i,j)))]
    ts=[[row[0]*row[1]/sum(row),row[0]*row[2]/sum(row),row[1]*row[2]/sum(row)] for row in R]
    oldtimes=ts[0]+ts[1]+[C/fs,Tac,Tcb]
    newtimes=[A,B,C,Tac,Tcb]
    ell=[F(rng.randrange(-8,9)) for _ in range(6)]
    ell[root]=-sum(ell[i] for i in range(6) if i!=root)
    oldmat,oldlab=matlap(old_edges,oldtimes,6,root)
    # Reduced vertices are (0,1,2,5); use contiguous indexing.
    ren={0:0,1:1,2:2,5:3}
    newmat,newlab0=matlap([(ren[a],ren[b]) for a,b in new_edges],newtimes,4,root)
    newlab=[(0,1,2,5)[i] for i in newlab0]
    po=oldmat.inv()*S.Matrix([ell[i] for i in oldlab])
    qo={vertex:F(s) for vertex,s in zip(oldlab,po)}
    qo[root]=F(0)
    redsrc={a:ell[a] for a in newlab}
    for i in range(2):
        for a in range(3):
            if a!=root:
                redsrc[a]+=ell[3+i]*p[i][pairkey(*set(range(3)).difference({a}))].v
    pn=newmat.inv()*S.Matrix([redsrc[a] for a in newlab])
    qn={vertex:F(s) for vertex,s in zip(newlab,pn)}
    qn[root]=F(0)
    assert all(qo[a]==qn[a] for a in newlab)
    G=[sum(1/t.v for t in row) for row in ts]
    xa=[sum(qn[a]*p[i][pairkey(*set(range(3)).difference({a}))].v for a in range(3)) for i in range(2)]
    Y=[ell[3+i]/G[i] for i in range(2)]
    assert all(qo[3+i]==xa[i]+Y[i] for i in range(2))
    old=[edgeform((qo[a],qo[b]),t) for (a,b),t in zip(old_edges,oldtimes)]
    new=[edgeform((qn[a],qn[b]),t) for (a,b),t in zip(new_edges,newtimes)]
    def d(i,a,b):
        c=3-a-b
        return formsum((-(qn[a]-qn[b]),frac[i][pairkey(a,b)].loggrad()),
                        (qn[a]-xa[i]-Y[i],p[i][pairkey(a,c)].loggrad()),
                        (xa[i]-qn[b]+Y[i],p[i][pairkey(b,c)].loggrad()))
    d0=formsum((-(qn[1]-qn[2]),fs.loggrad()))
    for i,j in product(range(2),(1,2)):
        assert formsum((1,old[3*i+j]),(-1,old[3*i]),(-1,new[j-1]))==d(i,0,j)
        Pcount+=ORDER
    predictions=[formsum((1,d(1,0,1)),(-1,d(0,0,1))),
                 formsum((1,d(1,0,2)),(-1,d(0,0,2))),
                 formsum((1,new[0]),(-1,new[1]),(1,new[2]),(1,d(0,0,1)),(-1,d(0,0,2)),(1,d0)),
                 formsum((1,new[3]),(1,new[4]),(-1,new[2]),(-1,d0))]
    literals=[formsum((1,old[4]),(-1,old[3]),(-1,old[1]),(1,old[0])),
              formsum((1,old[5]),(-1,old[3]),(-1,old[2]),(1,old[0])),
              formsum((1,old[1]),(-1,old[2]),(1,old[6])),
              formsum((1,old[7]),(1,old[8]),(-1,old[6]))]
    assert predictions==literals
    Pcount+=4*ORDER
    cov=S.diag(newmat.inv()/2,1/(2*S.Rational(G[0])),1/(2*S.Rational(G[1])))
    Amap=S.zeros(5)
    for a in oldlab:
        if a in newlab:
            Amap[oldlab.index(a),newlab.index(a)]=1
        else:
            i=a-3
            for b in (0,1):
                Amap[oldlab.index(a),newlab.index(b)]=S.Rational(p[i][pairkey(*set(range(3)).difference({b}))].v)
            Amap[oldlab.index(a),3+i]=1
    assert oldmat.inv()/2==Amap*cov*Amap.T
    Gcount+=25
print("exact paired path and cycle differential components:",Pcount)
print("exact original vs reduced-plus-center covariance entries:",Gcount)

# First simplex integration: cancel the radical with the same
# orientation sign as the explicit r3 chart.  Verify without copying
# the simplification into the equality to be tested.
b,d,L,v=S.symbols("b d L v",positive=True)
r=(L-b*v*v)/(1+d*v*v)
assert S.factor((L-r)*(b+d*r)-v*v*(b+d*L)**2/(1+d*v*v)**2)==0
assert S.factor(S.diff(r,v)+2*v*(b+d*L)/(1+d*v*v)**2)==0
# Second simplex integration: if K=b2+d2 and Q2=K-d2*(1-r4),
# y=sqrt Q2 and sqrt(1-r4) lie on this conic.
b2,d2,z=S.symbols("b2 d2 z",positive=True)
K=b2+d2
L=4*K*z**2/(d2*(1+z*z)**2)
y2=K*(1-z*z)**2/(1+z*z)**2
assert S.cancel(y2+d2*L-K)==0
print("paired square-root conic substitutions: PASS")

# Independently compare direct 2D quadrature on the paired simplex
# to a closed two-angle formula for the unit rational numerator.
# This is a fibre-geometry control, not a claim that the graph's
# whole density has unit numerator.
import mpmath as mp
mp.mp.dps=35
for b,d,b2,d2 in [(1,2,3,4),(3,1,2,5),(4,6,1,2),(2,7,3,1)]:
    K=b2+d2
    k=mp.sqrt(mp.mpf(d)/(b*d2))
    A=k*k*K
    y0=mp.sqrt(b2)
    th0=mp.asin(mp.sqrt(mp.mpf(b2)/K))
    th1=mp.pi/2
    bracket=(-y0*mp.atan(k*mp.sqrt(d2))
             +mp.sqrt(1+A)/k*(mp.pi/2-mp.atan(mp.tan(th0)/mp.sqrt(1+A)))
             -(th1-th0)/k)
    val=4*bracket/(d2*mp.sqrt(d))
    # Inner substitution removes the endpoint square root with
    # r3=(1-r4)(1-z^2). Then integrate both coordinates numerically.
    direct=mp.quad(lambda r4:
        mp.quad(lambda z: 2*mp.sqrt(1-r4)/
                mp.sqrt((b+d*(1-r4)*(1-z*z))*(b2+d2*r4)),[0,1]),
        [0,1])
    assert abs(direct-val)<mp.mpf("1e-28")
    print("paired simplex geometry", (b,d,b2,d2), "unit-numerator integral",mp.nstr(val,15))
