"""Independent Gaussian-radial quadrature for the branch-axis Ward tail."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from itertools import product
import sympy as S

aa,ww,mu,kap,l1=S.symbols("aa ww mu kap l1",positive=True)
br=kap*ww*((3+mu)/4-mu*(ww-aa)/2)+(ww-aa)*(kap*mu+l1)/2
inner=S.integrate(S.sqrt(aa)*(1-2*aa)*br,(aa,0,ww))
outer=S.integrate(S.exp(-ww)*inner/ww**2,(ww,0,S.oo))
answer=S.factor(2*S.pi**S.Rational(3,2)*S.integrate(outer/S.sqrt(mu),(mu,0,1)))
assert S.expand(answer+8*S.pi**2*(10*kap+l1)/105)==0
print("Exact gamma-beta moment:",answer)

def direct(a,n,l0,l1,l2):
    pts,wt=leggauss(n)
    y=(pts+1)/2; z=wt/2
    mu,t,r=np.ix_(y*y,y,(1-np.cos(np.pi*y))/2)
    M=(1-t)/(mu*(1-mu))
    D=mu*M
    et=(1-mu)*M
    B=r*et; G=(1-r)*et
    kap=l0+l2/2
    hb=-B*(kap*(t+D)+l1*D)/M
    hd=-D*(l1*et-kap*t)/M
    integrand=np.zeros((n,n,n))
    for chi,sig,tau in product((-1,1),repeat=3):
        center=(a*(B+tau*G)+sig*D)/M
        efe=t*(a-chi)**2+B*(a-center)**2+D*(sig-center)**2+G*(tau*a-center)**2
        L0=-hb*D-sig*hd*B*a
        L1=sig*(hb*D+hd*B)
        h1=(a-tau*center)*(L0+L1*center)
        h0=-tau*L1/(2*M)
        integrand+=(a-chi)*(np.pi/4*h1/efe**1.5+np.pi/2*h0/np.sqrt(efe))
    return np.einsum('i,j,k,ijk->',2*z,z,np.pi*z,np.sqrt(t)/(1-t)*integrand)

for l0,l1v,l2 in ((-1,2,3),(0,1,0),(1,0,1)):
    target=-8*np.pi**2*(10*(l0+l2/2)+l1v)/105
    for a in (.08,.02,.004):
        x1=direct(a,52,l0,l1v,l2)/a**2
        x2=direct(a,80,l0,l1v,l2)/a**2
        assert abs(x1-x2)<4e-5,(a,x1,x2)
        print("sources",l0,l1v,l2,"scaled height",a,"direct tail/a²",x2,"limit",target)
    assert abs(x2-target)<.05
