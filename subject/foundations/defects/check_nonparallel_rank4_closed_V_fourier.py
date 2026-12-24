"""Independent nested radial/position quadrature vs exact positive-anchor V transform."""
import math
import numpy as np
from scipy.integrate import quad
from scipy.special import sici

def V_from_heat(u):
    scale=max(1,abs(u))
    a,b=(1-u)/scale,(1+u)/scale
    def radial(t):
        aa=a*a+t*t; bb=b*b+t*t
        dif=a/math.sqrt(aa)-b/math.sqrt(bb)
        return 2*t**3*dif*dif/(aa*bb)**1.5
    out=quad(radial,0,np.inf,epsabs=2e-10,epsrel=1e-10,limit=180)[0]
    return math.pi**2/(16*scale*scale)*out

def V_elementary(u):
    if u==0: return 0.
    if abs(u)==1: return math.pi**2/48
    L=math.log(abs((1+u)/(1-u)))
    return math.pi**2/16 * (1/(3*max(1,abs(u))**2)-(1-u*u)*((1+u*u)*L-2*u)/(8*u**3))

def closed(p):
    if p==0: return math.pi**2/12
    a=sici(p)[0]-math.pi/2
    U=(math.cos(p)+math.sin(p)/p+p*a)/2
    return math.pi**2/16*((4/3-math.pi*p/4)*U+math.pi/4*(p*math.cos(p)-math.sin(p))/p**2)

for u in (.015,.2,.7,1.,1.001,1.5,3.,10.,100.):
    assert abs(V_from_heat(u)-V_elementary(u)) < 2e-9
for p in (0.,.003,.1,1.,3.,8.):
    near=quad(lambda u:V_from_heat(u)*math.cos(p*u),0,1,epsabs=2e-9,limit=220)[0]
    if p:
        far=quad(V_from_heat,1,np.inf,weight='cos',wvar=p,epsabs=3e-9,limlst=150,limit=220)[0]
    else:
        far=quad(V_from_heat,1,np.inf,epsabs=3e-9,limit=220)[0]
    actual=2*(near+far)
    target=closed(p)
    assert abs(actual-target)<3e-7
    print(f"p={p:5.3f}, nested heat {actual: .12f}, closed {target: .12f}, gap {abs(actual-target):.2e}")
print("Original radial-variable heat quadrature independently agrees with every closed transform.")
