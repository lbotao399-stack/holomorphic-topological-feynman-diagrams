from fractions import Fraction as F
from itertools import product
from math import pi
from scipy.integrate import quad
from scipy.special import sici
import numpy as np
edges=((0,1),(0,3),(3,1),(0,4),(4,1),(0,2),(1,2),(0,5),(5,2))
for signs in product((-1,1),repeat=9):
    out=[sum(i==v for i,j in edges) for v in range(1,6)]
    degree=[sum(v in ij for ij in edges) for v in range(1,6)]
    parity=[(-1)**(o+1)*np.prod([c for c,ij in zip(signs,edges) if v in ij]) for v,o in zip(range(1,6),out)]
    for flip in product((-1,1),repeat=5):
        f=(1,)+flip
        heat=np.prod([f[i] for i,j in edges])
        orient=np.prod(flip)
        label=np.prod([c for c,(i,j) in zip(signs,edges) if f[i]*f[j]==-1])
        assert heat*orient*label*np.prod([a for a,b in zip(parity,flip) if b==-1])==1
assert out==[1,0,1,1,1] and degree==[4,3,2,2,2]
print("512 BC labels x 32 vertex switches: exact parity certificate")
def U(w):
    if w==0:return 1.
    return (np.cos(w)+np.sin(w)/w+w*(sici(w)[0]-pi/2))/2
def closed(w):
    if w==0:return pi*pi/12
    return pi*pi/16*((4/3+pi*w/4)*U(w)-pi*(w*np.cos(w)-np.sin(w))/(4*w*w))
def radial(u):
    a,b=1-u,1+u
    def fun(h):
        v,w=a*a+h,b*b+h
        return h*(a/np.sqrt(v)+b/np.sqrt(w))**2/(v*w)**1.5
    if u<2:
        I=quad(fun,0,np.inf,epsabs=2e-10)[0]
    else:
        I=quad(lambda y: u*u*fun(u*u*y),0,np.inf,epsabs=1e-16)[0]
    return pi*pi/16*I
for p in [0.,.03,.3,1.,pi/2,3.]:
    low=quad(lambda u: 2*radial(u)*np.cos(p*u),0,2,points=[1],epsabs=2e-8)[0]
    if p:
        high=quad(lambda u: 2*radial(u),2,np.inf,weight='cos',wvar=p,epsabs=2e-8)[0]
    else:
        high=quad(lambda u: 2*radial(u),2,np.inf,epsabs=2e-8)[0]
    assert abs(low+high-closed(p))<2e-7, (p,low,high,closed(p))
    print("raw radial vs Fourier",p,low+high,closed(p))
mass_2=2*(quad(lambda u: u*u*radial(u),0,2,points=[1],epsabs=1e-8)[0]+quad(lambda u: u*u*radial(u),2,np.inf,epsabs=1e-8)[0])
assert abs(mass_2-(pi**4/128-pi*pi/36))<2e-7
assert abs(100**4*radial(100)-pi*pi/80)<1e-4
print("second moment",mass_2)
print("N sine benchmark",-16*pi*pi/9)
