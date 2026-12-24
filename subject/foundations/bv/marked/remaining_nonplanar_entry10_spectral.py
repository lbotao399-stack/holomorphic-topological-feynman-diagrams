from math import factorial,pi
import numpy as np
from scipy.special import assoc_legendre_p_all,lqmn
from numpy.polynomial.legendre import leggauss
a=.5;xa,xb=1.4,2.1;ya,yb=.21,-.37
ru=a*np.sqrt((xa*xa-1)*(1-ya*ya));rv=a*np.sqrt((xb*xb-1)*(1-yb*yb))
su=a*xa*ya;sv=a*xb*yb
A=ru*ru+rv*rv+(su-sv)**2;B=2*ru*rv
x,w=leggauss(140);ph=pi*(1+x)
maxm=6;L=64
P=assoc_legendre_p_all(L,maxm,xa,branch_cut=3)[0,:,:maxm+1].T
Q=lqmn(maxm,L,xb)[0]
U=assoc_legendre_p_all(L,maxm,ya)[0,:,:maxm+1].T
V=assoc_legendre_p_all(L,maxm,yb)[0,:,:maxm+1].T
for m in range(maxm+1):
 val=sum(((-1)**m/a)*(2*l+1)*(2 if m else 1)*(factorial(l-m)/factorial(l+m))**2*P[m,l]*Q[m,l]*U[m,l]*V[m,l] for l in range(m,L+1))
 # cosine Fourier coefficient
 exact=np.dot(w,np.cos(m*ph)/np.sqrt(A-B*np.cos(ph)))*(1 if m else .5)
 print('PROLATE_NEUMANN_COEFFICIENT',m,val,exact,abs(val-exact),flush=True)
 assert abs(val-exact)<2e-12
