import numpy as np
from numpy.polynomial.legendre import leggauss
import sympy as q
from itertools import permutations
u=q.symbols("u0:3")
transverse=q.Matrix([[0,0],[1,0],[q.Rational(3,10),q.Rational(4,5)]])
z=u
R=[q.sqrt(sum((transverse[i,k]-transverse[j,k])**2 for k in range(2))+(z[i]-z[j])**2) for i,j in [(0,1),(0,2),(1,2)]]
test=tuple(map(q.Integer,(0,1,2)))
pred=(-4*q.pi*q.diff(q.log(sum(R)),*u)).subs(dict(zip(u,test))).evalf(45)
x0=np.array(transverse,dtype=float); y0=np.array(test,dtype=float)
D=(np.sum((x0[:,None,:]-x0[None,:,:])**2,axis=2)+(y0[:,None]-y0[None,:])**2)
def sch(n):
    x,w=leggauss(n);x=(1+x)/2;w=w/2
    rho=x[:,None]; z=x[None,:]
    p=np.broadcast_arrays(np.ones_like(rho),rho,rho*z*z)
    total=1+rho+rho*z*z
    ans=0.
    for order in permutations(range(3)):
        a=np.stack([p[j]/total for j in order],axis=-1)
        U=.5*np.einsum("...i,ij,...j->...",a,D,a)
        mu=np.sum(a*y0,axis=-1)
        d=mu[...,None]-y0
        factor=8*np.sqrt(np.prod(a,axis=-1))*(2*np.prod(d,axis=-1)/U**3+np.sum(d,axis=-1)/(2*U**2))
        ans+=np.sum(factor*(2*rho*z/total**3)*w[:,None]*w[None,:])
    return ans
print("perimeter derivative",pred)
for n in (28,56,112):
    v=sch(n);print("Schwinger sector quadrature",n,format(v,'.16g'),"difference",format(v-float(pred),'.4g'))
assert abs(sch(112)-float(pred))<2e-12
