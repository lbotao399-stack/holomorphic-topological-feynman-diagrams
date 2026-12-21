import numpy as np
from numpy.polynomial.legendre import leggauss
s,w=leggauss(96); t=np.pi/4*(s+1); rr=np.sin(t)[:,None,None]**2
def run(b):
 a,c=1.,b+2.; D=c-b; h0=b*b
 ee=.125*np.exp(2j*np.pi*np.arange(48)/48); yy=.5*np.exp(2j*np.pi*np.arange(64)/64)
 E=ee[None,:,None]/yy[None,None,:]; y=yy[None,None,:]; e=E*y
 theta=1-y*rr/D;eps=h0+e-a*a
 k=(a*(a+b+y)+eps)*(1-rr)/(2*b+y-E)
 G=np.expm1(k)/k;J=2*np.exp(k)-G
 # Direct substitution into the physical v form, factoring only the common r^-1/2(1-r)^-1/2.
 T=np.sqrt(theta)*np.sqrt(1+(a+b)*rr/(c-a)-E/(b-a)+e*rr/((b-a)*(c-a)))
 F=-eps*(1-rr)**2*T*(2*b+y-E)**(-2.5)*G
 H=-0.5*T*(2*b+y-E)**(-1.5)*J
 common=w*np.pi/2/((b-a)**1.5*np.sqrt((c-a)*D))
 L=-np.sum(common[:,None]*np.mean(F*y,axis=2),axis=0)
 M=-np.sum(common[:,None]*np.mean(H,axis=2),axis=0)
 l=lambda n:np.mean(L*np.exp(-2j*np.pi*n*np.arange(48)/48))/.125**n
 m=lambda n:np.mean(M*np.exp(-2j*np.pi*n*np.arange(48)/48))/.125**n
 H0=4*h0*l(1)+8*h0*h0/3*l(2)-2*h0/3*m(0)
 
 H1=5*l(1)+(40*h0/3)*l(2)+8*h0*h0*l(3)-2*m(0)/3-2*h0*m(1)/3
 return H0,H1
for b,ref,n1 in [(2.,0.1096652816441278,None),(3.,-0.04613303750732221,None),(2.565221098970,8.034023246329173e-14,-0.03586532813273128)]:
 z,z1=run(b)
 print('independent Cauchy physical R0,R1',b,z,z1)
 assert abs(z-ref)<1e-12
 if n1 is not None:assert abs(z1-n1)<1e-11
