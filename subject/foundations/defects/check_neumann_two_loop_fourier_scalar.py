"""Independent elementary radial evaluation and scalar Fourier checks."""
import numpy as np
from scipy.integrate import quad
from scipy.special import sici
import mpmath as mp

def ker(x):
    if x == 0: return 0.
    if x == 1: return -1/3
    R=abs(1-x)
    S=1+x
    dd=4*x
    q=dd**.5
    an=np.sign(1-x)
    return (2/3)*(1-an)+2/dd*(an*S*S*(1-R*np.arctan(q/R)/q)-R*R*(S*np.arctanh(q/S)/q-1))
def nested(u):
    a,c=1-u,1+u
    def f(s):
        m=a/np.sqrt(a*a+s)+c/np.sqrt(c*c+s)
        co=(a/(a*a+s)**1.5-c/(c*c+s)**1.5)/2
        return m*m*co
    return quad(f,0,np.inf,epsabs=1e-11,epsrel=1e-11)[0]

for x in (.01,.1,.5,.99,1.01,1.5,2.,8.,20.):
    assert abs(ker(x)-nested(x))<5e-10,(x,ker(x),nested(x))
print("9 independent radial-integral checks of the elementary scalar kernel.")
for x in (10.,20.,40.,80.,160.):
    print("u=%g: u² k_1(u)=%+.10f"%(x,ker(x)*x*x))
def amplitude(p):
    U=80
    c=-64/105
    func=lambda x:np.sin(p*x)*ker(x)
    integ=sum(quad(func,a,b,epsabs=1e-12,epsrel=1e-12)[0] for a,b in zip((0,1,2,10),(1,2,10,U)))
    ci=sici(p*U)[1]
    tail=c*(np.sin(p*U)/U-p*ci)
    return np.pi*p*(integ+tail)/2
for p in (.24,.1,.03,.01,.001,.0001):
    v=amplitude(p)
    print("pA=%g: unit-source amplitude=%+.12g; /v²log(1/v)=%+.8f"%(p,v,v/(p*p*np.log(1/p))))
print("Predicted asymptotic coefficient =", -32*np.pi/105)

for p in (10,20,40,80,160):
    U=80
    integ=sum(quad(ker,a,b,weight='sin',wvar=p,epsabs=1e-10,epsrel=1e-10)[0] for a,b in ((0,1),(1,2),(2,10),(10,U)))
    tail=(-64/105)*(np.sin(p*U)/U-p*sici(p*U)[1])
    got=np.pi*p*(integ+tail)/2
    lead=-(4*np.pi/3)*np.cos(p)
    print("large pA=%g amplitude=%+.10f leading=%+.10f difference=%+.8g"%(p,got,lead,got-lead))
