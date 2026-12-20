
import sys
import numpy as np
from scipy.special import roots_legendre,zeta
from math import pi
def grid(edges,n):
    x,w=roots_legendre(n)
    return (np.concatenate([a+(x+1)*(b-a)/2 for a,b in zip(edges,edges[1:])]),
            np.concatenate([w*(b-a)/2 for a,b in zip(edges,edges[1:])]))

from scipy.special import spence
def bare(n,trunc):
    R,Wr=grid([-trunc,-6,-3,-1,-.3,-.08,0,.08,.3,1,3,6,trunc],n)
    T,Wt=grid([0,.01,.06,.25,.8,1.6,pi],n)
    z=np.exp(R[:,None]+1j*T[None,:])
    BD=spence(1-z).imag+R[:,None]*np.angle(1-z)
    return 64/pi*np.sum(Wr[:,None]*Wt[None,:]*BD**4/np.sin(T)[None,:]**2)
import mpmath as mp
mp.mp.dps=30
s53=mp.nsum(lambda n:(mp.zeta(3)-mp.zeta(3,n))/n**5,[1,mp.inf])
W=-mp.mpf(6912)/5*s53+mp.mpf(16704)/5*mp.zeta(8)-2592*mp.zeta(3)*mp.zeta(5)
print("descending primary Eq. (27) converted",W,flush=True)
for n,d in [(20,16),(40,22),(70,28)]:
 x=bare(n,d)
 print(n,d,x,"deviation",x-float(W),flush=True)
