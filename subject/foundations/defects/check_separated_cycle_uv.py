"""Check one-loop separated diamond UV formulas against literal Schwinger faces."""
import itertools
import math
import mpmath as mp
import numpy as np
from numpy.polynomial.legendre import leggauss

# Vertices a, v, w, b; edges a-v, v-b, a-w, w-b.
INC=np.array([[1.,-1.,0.,0.],[0.,1.,0.,-1.],[1.,0.,-1.,0.],[0.,0.,1.,-1.]])


def gauss(t,fr,fix,src):
    cols=[c for c in range(4) if c not in fr]
    V=INC[:,cols]; F=INC[:,fr]
    A=V.T@(V/t[:,None]); Lbf=V.T@(F/t[:,None])
    Lff=F.T@(F/t[:,None]); E=-np.linalg.solve(A,Lbf)
    S=Lff+Lbf.T@E
    j=(V@(E@np.conj(fix)+np.linalg.solve(A,src))+F@np.conj(fix))/t
    pref=np.exp(src@(E@fix)-np.conj(fix)@S@fix)/(np.linalg.det(A)*math.prod(t))
    return V,j,pref


def scale(a,b,c,x0,y0):
    """Integral of x^a y^b e^(-x-y)/(x+y)^c in a rectangular quadrant."""
    d=x0+y0
    if d==0:
        return (mp.factorial(a)*mp.factorial(b)*mp.gamma(a+b-c+2)
                /mp.factorial(a+b+1))
    result=0
    for k in range(b+1):
        w=(-1)**k*math.comb(b,k)/(mp.mpf(a+k+1))
        for p in range(a+k+2):
            z=w*math.comb(a+k+1,p)*(-y0)**(a+k+1-p)
            if z:
                result+=z*mp.gammainc(1+b-k+p-c,d,mp.inf)
        z=w*x0**(a+k+1)
        if z: result-=z*mp.gammainc(1+b-k-c,d,mp.inf)
    return result


def exact(a,b,lamA,lamB,lv,lw,lb,L,word=None):
    Delta=a-b; rho=abs(Delta)**2
    def at(r,p,face):
        A=(1-r)*lv; B=lb+lv+p*lw
        E=mp.exp(lamA*(a-Delta*r)+lamB*(a-Delta*p))
        x0=rho*max(r,1-r)/L; y0=rho*max(p,1-p)/L
        if face==0:
            integ=[(1,0,2,-mp.conj(Delta)*lamB*(B-A)/rho),
                   (1,0,1,-mp.conj(Delta)**2*lw/rho**2)]
        else:
            integ=[(0,1,2,-mp.conj(Delta)*lamA*(B-A)/rho),
                   (0,1,1,-mp.conj(Delta)**2*lv/rho**2)]
        if word=="anchor":
            weights=[(1,0,0,mp.conj(Delta)/rho),(0,0,0,lamA*(r-1))]
        elif word=="root":
            weights=[(1,0,1,-B),(0,1,1,-A)]
        else:
            weights=[(0,0,0,1)]
        return E*sum(z*zz*scale(a+aa,b+bb,c+cc,x0,y0)
                     for a,b,c,z in integ for aa,bb,cc,zz in weights if z*zz)
    return sum((2*end-1)*(mp.quad(lambda p:at(end,p,0),[0,.5,1])
                          +mp.quad(lambda r:at(r,end,1),[0,.5,1])) for end in (0,1))

def literal(eps,L,a,b,lamA,lamB,lv,lw,lb,nquad,word=None):
    nodes,weights=leggauss(nquad)
    nodes=eps+(1+nodes)*(L-eps)/2
    weights*=(L-eps)/2
    total=0.
    for missing in range(4):
        es=[e for e in range(4) if e!=missing]
        for ijk in itertools.product(range(nquad),repeat=3):
            t=np.full(4,eps); t[es]=nodes[list(ijk)]
            V,J,z=gauss(t,[0,3],np.array([a,b]),np.array([lamA,lamB]))
            W,Y,w=gauss(t,[0],np.array([0.]),np.array([lv,lw,lb]))
            X=np.zeros((4,3)); G=np.zeros((4,3))
            for ix,e in enumerate(es):
                X[e,ix]=-J[e]; G[e,ix]=-Y[e]
            ext=0.
            for c in range(3):
                pair=[i for i in range(3) if i!=c]
                ext+=(-1)**c*np.linalg.det(np.column_stack([V,X[:,pair]]))*(
                     np.linalg.det(np.column_stack([W,G[:,c]])))
            mark=J[0] if word=='anchor' else Y[0] if word=='root' else 1
            total+=(-1)**missing*z*w*ext*mark*math.prod(weights[i] for i in ijk)
    return total


if __name__=="__main__":
    mp.mp.dps=32
    simple=(1.,0.,1.,1.,0.,0.,1.)
    full=(0.8,-0.3,0.5,0.9,0.3,-0.2,0.4)
    for data,word in ((simple,None),(full,None),(simple,"anchor"),(simple,"root")):
        target=float(exact(*data,mp.mpf("1.6"),word))
        vals=[literal(ep,1.6,*data,20,word) for ep in (0.002,0.00002)]
        errs=[abs(x-target) for x in vals]
        print(word or "bare","finite-upper UV",target,"literal errors",errs)
        assert errs[1]<0.001 and errs[1]<errs[0]
    for word,value in ((None,(mp.e-1)**2),("anchor",-(mp.e-1)),
                       ("root",-(mp.e-1)**2/2)):
        computed=exact(*simple,mp.inf,word)
        print("infinite upper",word or "bare",mp.nstr(computed,24))
        assert abs(computed-value)<mp.mpf("1e-28")
