"""Exact and independent numerical checks of the mixed angular cusp."""
import sympy as S
import numpy as np
from scipy.special import roots_laguerre, roots_chebyt
from scipy.integrate import quad

r=S.symbols("r",positive=True)
branch_ratio=S.integrate(r*(2*r-1)/S.sqrt(r*(1-r)),(r,0,1))
ad=S.beta(S.Rational(3,2),S.Rational(3,2))
strip=S.expand_func(S.simplify(2*branch_ratio*(2*ad)))
assert branch_ratio==S.pi/4 and S.simplify(strip-S.pi**2/8)==0
# I_J = -1/2 * integral_0^infty log((1+t)/|1-t|) dt/t;
# split t=1, invert exterior, and sum only odd Taylor coefficients.
jmass=-S.simplify(2*S.Rational(3,4)*S.zeta(2))
assert jmass==-S.pi**2/4
print("Exact strip coefficient per lambda1:",strip,"; universal J mass:",jmass)
print("Mixed angle cusp per lambda1 lambda2:", S.simplify(-2*strip*jmass/S.pi))

def J(a,b):
    def zlog(x): return x*np.log(abs(x)) if x else 0.
    return zlog(a)-(zlog(a+b)+zlog(a-b))/2
val=sum(quad(lambda y:J(y,1)/y,a,b,epsabs=1e-8)[0] for a,b in ((0,1),(1,100)))
# J(y,1)/y=-1/(2y²)+O(y^-4) on the omitted tail.
val-=1/200
print("Independent J mass quadrature:",val)
assert abs(val+np.pi**2/4)<1e-6

def strip_check(u,n,l0,l1,l2):
    H,wtH=roots_laguerre(n)
    ang,wtR=roots_chebyt(n)
    r=(1+ang)/2
    LL,R1,SS,R2=np.ix_(H,r,H,r)
    A=LL*R1; Z=LL*(1-R1)
    B=SS*R2; G=SS*(1-R2)
    out=0.
    for w in (1-u,1+u):
        a=1/A; d=w*w/Z; b=u*u/B; Y=u*u/G
        X=a+d; Delta=X*Y+b*(X+Y)
        h1=l1*a-l0*b; h2=l2*Y/2-l0*b
        ell1=((Y+b)*h1-b*h2)/Delta
        ha=l1-ell1; hd=-ell1
        F=Y/Delta*(1-2*G)*(2*ha-hd*(1-2*A)*w/Z)
        out+=2*np.einsum('i,j,k,l,ijkl->',wtH,wtR,wtH,wtR,F)
    return out
for u in (.1,.03,.01,.003):
    v=strip_check(u,36,-1,2,3)
    print("u=%g, scaled V(1,u)=%+.9f; target %+.9f"%(u,v,np.pi**2/4))
assert abs(v-np.pi**2/4)<.02
