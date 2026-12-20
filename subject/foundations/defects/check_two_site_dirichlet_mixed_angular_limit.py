"""Dirichlet mixed angular strip and universal Mellin mass checks."""
import sympy as S
import numpy as np
from scipy.special import roots_laguerre,roots_chebyt
from scipy.integrate import quad

r=S.symbols('r',positive=True)
yb=S.integrate(r*(1-2*r)/S.sqrt(r*(1-r)),(r,0,1))
ad=S.expand_func(S.beta(S.Rational(3,2),S.Rational(3,2)))
assert yb==-S.pi/4 and ad==S.pi/8
strip=S.simplify(2*yb*(2*ad))
assert strip==-S.pi**2/8
# L1(1,z) / z: even split by 1/z and odd series.
L1mass=2*S.Rational(3,4)*S.zeta(2)
# L2(1,z): [0,1] contributes -log 2; [1,infty] contributes +log 2.
L2small=S.integrate(S.log(r)-S.log(1-r*r)/2,(r,0,1))
L2large=S.log(2)
assert L1mass==S.pi**2/4 and S.simplify(L2small+L2large)==0
print("Exact strip",strip,"; radial log masses",L1mass,"and",L2small+L2large)

def UV(u,n,l0,l1,l2):
    H,wtH=roots_laguerre(n)
    ang,wtR=roots_chebyt(n)
    r=(1+ang)/2
    LL,R1,SS,R2=np.ix_(H,r,H,r)
    A=LL*R1; Z=LL*(1-R1)
    B=SS*R2; G=SS*(1-R2)
    a=1/A; b=u*u/B; Y=u*u/G
    outU=outV=0.
    for sig in (1,-1):
        w=1-sig*u
        d=w*w/Z
        X=a+d; Delta=X*Y+b*(X+Y)
        ell1=(Y*(l1*a-(l0+l2/2)*b)+b*l1*a)/Delta
        ell2=(Y*l2/2*(X+b)-b*(l1*a+l0*X))/Delta
        ha=l1-ell1; hd=-ell1; hb=-l0-ell1-ell2
        FU=-2*Y/Delta*(2*u*hb*sig*np.sign(w)+hd*(1-2*B)*abs(w)/Z)
        FV=2*Y/Delta*(1-2*B)/u*(ha*sig*np.sign(w)/A+hd*sig*abs(w)/Z)
        outU+=np.einsum('i,j,k,l,ijkl->',wtH,wtR,wtH,wtR,FU)
        outV+=np.einsum('i,j,k,l,ijkl->',wtH,wtR,wtH,wtR,FV)
    return outU,outV
for u in (.1,.03,.01,.003):
    a,b=UV(u,36,-1,2,3)
    print("u=%g direct uU=%+.10f; V=%+.10f; targets %+.10f %+.10f"%(u,a,b,-np.pi**2/4,np.pi**2/4))
assert abs(a+np.pi**2/4)<.03 and abs(b-np.pi**2/4)<.03
