"""Exact dense Gaussian cross-checks for the rank-m parallel-junction Ward sign."""
from itertools import product, permutations
import sympy as S

def wick(mean,cov):
    if not mean: return S.S.One
    out = mean[0]*wick(mean[1:],cov[1:,1:])
    for i in range(1,len(mean)):
        ids=[k for k in range(1,len(mean)) if k!=i]
        out+=cov[0,i]*wick([mean[k] for k in ids],cov.extract(ids,ids))
    return S.factor(out)

for m in (2,3):
    N=2*m+1
    b=S.Rational(3,2)
    X=[S.Rational(4+i,2+i) for i in range(m)]
    r=[S.Rational(i+1,i+3) for i in range(m)]
    T=S.diag(b,*[q for i,x in enumerate(X) for q in (x*r[i],x*(1-r[i]))])
    w=S.Rational(2,3)
    p=S.Rational(3,5)
    for sig in product((-1,1),repeat=m):
        G=S.zeros(N,m+1)
        h=S.zeros(N,1)
        G[0,0]=-1; h[0]=w
        for i,sig_i in enumerate(sig):
            a,d=1+2*i,2+2*i
            G[a,i+1]=-1; h[a]=w
            G[d,i+1]=1; G[d,0]=-sig_i
        A=G.T*T.inv()*G
        Ai=A.inv()
        src=S.zeros(m+1,1); src[0]=p
        mean=Ai*(-G.T*T.inv()*h+S.I*src/2)
        J=T.inv()*(h+G*mean)
        V=T.inv()*G*Ai*G.T*T.inv()/2
        U=S.prod(T.diagonal())*A.det()
        # Compare every m-slot coefficient in base times (b,X_1,...,X_m).
        Q=1/b+sum(1/x for x in X)
        signs=[1,*sig]
        totals=[b,*X]
        mbar=w*(1/b+sum(s/x for s,x in zip(sig,X)))/Q+S.I*p/(2*Q)
        for skip in range(m+1):
            ids=[i for i in range(m+1) if i!=skip]
            opts=[[(0,S.S.One)] if i==0 else [(2*i-1,r[i-1]),(2*i,1-r[i-1])] for i in ids]
            dense=0
            for picked in product(*opts):
                ed=[q[0] for q in picked]
                wgt=S.prod(q[1] for q in picked)
                E=S.eye(N)[:,ed]
                dense+=wgt*G.row_join(E).det()*(-1)**m*wick([J[e] for e in ed],V.extract(ed,ed))/S.sqrt(U)
            Dm=[w-signs[i]*mbar for i in ids]
            cov=S.Matrix([[signs[i]*signs[j]/(2*Q) for j in ids] for i in ids])
            scale=(-1)**(m*(m+1)//2+skip+m+1)*signs[skip]/S.sqrt(Q*S.prod(totals))
            expected=scale*wick(Dm,cov)/S.prod(totals[i] for i in ids)
            assert S.simplify(dense-expected)==0,(m,sig,skip)
    print("rank",m,":",2**m*(m+1),"exact Gaussian base-slot comparisons")

# Orientation determinants independent of Wick contractions.
for m in (2,3,4):
    b=S.symbols("b")
    x=S.symbols("x1:"+str(m+1))
    r=S.symbols("r1:"+str(m+1))
    t=S.Matrix([b]+[q for u,v in zip(x,r) for q in (u*v,u*(1-v))])
    assert S.factor(t.jacobian([b,*x,*r]).det())==(-1)**(m*(m+1)//2)*S.prod(x)
    G=S.zeros(2*m+1,m+1)
    G[0,0]=-1
    for i in range(m):
        G[2*i+1,i+1]=-1
        G[2*i+2,i+1]=1; G[2*i+2,0]=-1
    E=S.eye(2*m+1)[:,[2*i+2 for i in range(m)]]
    assert G.row_join(E).det()==(-1)**(m*(m-1)//2+m+1)
print("Exact edge-time chart and integrated row orientation controls at ranks 2–4.")

r=S.symbols('r',positive=True)
Kpos=-(7*r**4-8*r**3-12*r*r*S.log(r)+8*r-7)/(2*(1-r*r)**2)
Kneg=(r**4-8*r**3+12*r*r*S.log(r)+8*r-1)/(2*(1-r*r)**2)
L=S.symbols('L')
W=S.cancel((2*(1-r)/(1+r)**3*Kpos+2*(1+r)/(1-r)**3*Kneg).subs(S.log(r),L))
bare=S.apart(W.subs(L,0),r)
logcoef=S.apart(S.diff(W,L),r)
simple=S.Rational(3,4)*(1/(1+r)+1/(1-r))
prim=S.integrate(logcoef-simple,r)
prim-=prim.subs(r,0)
F=S.integrate(S.apart(bare-prim/r,r),r)+prim*S.log(r)
assert S.limit(F,r,1,dir='-')-S.limit(F,r,0,dir='+')==S.Rational(8,3)
print("Exact rank-three moment: 16/3-3*pi²/8; rational endpoint difference 8/3.")

"""Independent one-dimensional scalar tests of the two rank-three cusps."""
import numpy as np
from scipy.integrate import quad
from scipy.special import sici

from math import comb
from scipy.special import hyp2f1

def kernel(u,theta,m):
    d=(1-u)/(1+u)
    r=abs(d)
    alpha=1 if d>=0 else -1
    if r<1e-7:
        return ((alpha+theta)**4-2*theta**4)/4
    z=1-r*r
    return sum(comb(3,j)*theta**j*(
        alpha**(4-j)*hyp2f1(j/2,1,3,z)
        -theta*alpha**(3-j)*(1 if j==3 else r*r*hyp2f1((j+3)/2,1,3,z)))
        for j in range(4))/4

for theta in (-1,1):
    for u0 in (.3,.7,1.3,3.4):
        rr=(1-u0)/(1+u0)
        def radial(y):
            B=rr/np.sqrt(rr*rr+y)+theta/np.sqrt(1+y)
            C=(rr/(rr*rr+y)**1.5-theta/(1+y)**1.5)/2
            return B**3*C
        direct=quad(radial,0,np.inf,epsabs=1e-11)[0]
        assert abs(direct-kernel(u0,theta,3))<1e-9
print("Eight independent rank-three radial quadratures check the special-function replay.")

for u in (8,16,32,64):
    print("u=%g: u³ k_N=%+.9g, u k_D=%+.9g"%(u,u**3*kernel(u,1,3),u*kernel(u,-1,3)))
    assert abs(u**3*kernel(u,1,3)+.4)<.02
    assert abs(u*kernel(u,-1,3)-4)<.02

U=35
cN=-.4
def nums(fun):
    return sum(quad(fun,a,b,epsabs=2e-9,epsrel=5e-8)[0] for a,b in ((0,1),(1,2),(2,10),(10,U)))
MN=nums(lambda x:x*kernel(x,1,3))+cN/U
def sin_tail3(v):
    z=v*U
    return (np.sin(z)/U**2+v*np.cos(z)/U-v*v*(np.pi/2-sici(z)[0]))/2
for v in (.1,.03,.01,.003):
    N=nums(lambda x:np.sin(v*x)*kernel(x,1,3))+cN*sin_tail3(v)
    D=nums(lambda x:np.sin(v*x)*kernel(x,-1,3))+4*(np.pi/2-sici(v*U)[0])
    f=-np.pi**1.5*v/2
    print("v=%g: Dirichlet amplitude/v=%+.9g; Neumann cusp residual/v³=%+.9g"%(v,f*D/v,f*(N-v*MN)/v**3))
print("Expected:",-np.pi**2.5,-np.pi**2.5/20)

print('Moment numeric and exact:',2*MN,16/3-3*np.pi**2/8)
