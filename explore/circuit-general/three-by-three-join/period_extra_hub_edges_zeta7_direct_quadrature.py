
import sys
import numpy as np
from scipy.special import roots_legendre,zeta
from math import pi
def grid(edges,n):
    x,w=roots_legendre(n)
    return (np.concatenate([a+(x+1)*(b-a)/2 for a,b in zip(edges,edges[1:])]),
            np.concatenate([w*(b-a)/2 for a,b in zip(edges,edges[1:])]))
def run(n,trunc):
    R,Wr=grid([-trunc,-6,-3,-1,-.3,-.08,0,.08,.3,1,3,6,trunc],n)
    T,Wt=grid([0,.01,.06,.25,.8,1.6,pi],n)
    x,w=grid([0,0.03,.1,.22,.38,.50,.62,.78,.9,.97,1],n+12)
    # sine-square redistribution at the two logarithmic parameter endpoints
    t=np.sin(pi*x/2)**2
    w=w*pi*np.sin(pi*x)/2
    A=np.exp(2*R)
    B=(np.exp(R[:,None])-1)**2+4*np.exp(R[:,None])*np.sin(T/2)**2
    H=np.zeros_like(B)
    ti=t[None,None,:]
    Tw=w[None,None,:]
    for lo in range(0,len(R),64):
        hi=min(len(R),lo+64)
        a=ti+A[lo:hi,None,None]*(1-ti)
        c=B[lo:hi,:,None]*ti*(1-ti)
        h=(a-c)/c
        L=np.zeros_like(h)
        close=np.abs(h)<3e-3
        far=~close
        L[close]=(1/2-h[close]/3+h[close]**2/4-h[close]**3/5+h[close]**4/6-h[close]**5/7)/c[close]
        L[far]=(h[far]-np.log(a/c)[far])/(c[far]*h[far]**2)
        H[lo:hi]=np.sum(Tw*L,axis=2)
    return 4/(3*pi)*np.sum(Wr[:,None]*Wt[None,:]*(A[:,None]**2)*np.sin(T)[None,:]**4*H**3)
z3,z5,z7=(zeta(x) for x in (3,5,7))
want=-1/4-23*z3+35*z5-9*z3*z3+21*z7/4
print("exact candidate",want,flush=True)
for n,d in [(18,16),(26,20),(36,24),(52,28)]:
    x=run(n,d)
    print(n,d,x,"deviation",x-want,flush=True)
