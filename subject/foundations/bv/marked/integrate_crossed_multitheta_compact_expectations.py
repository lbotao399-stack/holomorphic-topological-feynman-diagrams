import numpy as np
from numpy.polynomial.legendre import leggauss
from math import pi
def calc(n):
    X,W=leggauss(n);X=(1+X)/2;W=W/2
    a,b=np.meshgrid(X,X,indexing='ij')
    ww=W[:,None]*W[None,:]
    samples=[(a/2,b/2+0.5,ww/4,2),(a/2,a*b/2,ww*a/4,4)]
    vals=np.zeros(2)
    for r,wr in zip(X,W):
        h=1-r*r
        th=pi/2*X[:,None,None]
        H1=h*np.cos(th)**2;H2=h*np.sin(th)**2
        for c,e,jac,N in samples:
            A=c*(1-c)/H1;B=e*(1-e)/H2
            Delta=c-e;sigma=c+e-1
            D=A+B+Delta*Delta
            Z=A+B+sigma*sigma
            V=A-B+sigma*Delta
            f0=-32/15/D-64/105*Delta**2/D**2
            f1=8/3*Z/D-64/105*V**2/D**2-24/5*(2*c-1)*(2*e-1)/D
            ws=W[:,None,None]*jac[None,:,:]*N
            vals+=3*r*r*wr*np.array([np.sum(f*ws) for f in (f0,f1)])
    delta,l=-vals/6
    d=4/21
    return delta,l,(l+d+delta)/8,(l+d-delta)/4
for n in (12,24,40,64,96,128):
 print(n,calc(n),flush=True)
