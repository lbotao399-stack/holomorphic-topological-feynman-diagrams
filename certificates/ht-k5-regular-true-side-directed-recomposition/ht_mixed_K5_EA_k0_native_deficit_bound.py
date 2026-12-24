from fractions import Fraction as F
from importlib.machinery import SourceFileLoader
from math import comb
from pathlib import Path
from runpy import run_path
p=Path(__file__).resolve().parent
H=SourceFileLoader('k1',str(p/'ht_mixed_K5_EA_whole_k1_refined_Haar_sides.py')).load_module()
el,eh=H.elo,H.ehi
def low_g(R,N):
 s=F(0); h=F(R,N);D=10**14
 sei=lambda z: F(z.numerator*D//z.denominator,D)
 for i in range(N):
  t0=i*h;t1=t0+h
  x=el(2*t0); bl=(x-1)/(x+1)
  t=H.ch(t1)
  for j in range(N):
   c=H.ch((j+1)*h)
   q=t*c
   v=F(4,18)*c/(t**3*(c*c-bl*bl)*H.sqrthi(q+H.sqrthi(q*q-1)))
   s+=sei(v)
 return s*h*h
g=low_g(4,128);assert g>F(17638,100000); print("g lower",float(g))
def mom(j):
 x=F(1) # pair a+b/pi
 if j%2==0: return F(comb(j,j//2),2**j),F(0)
 for k in range(1,j,2): x*=F(k+1,k+2)
 return F(0),2*x
def upper(N):
 a,b=F(1),F(0);c=F(1,2)
 for n in range(1,N+1):
  for i in range(n+1):
   x,y=mom(i); a-=c*(-1)**i*comb(n,i)*x; b-=c*(-1)**i*comb(n,i)*y
  c*=F(2*n-1,2*n+2)
 return max(a+b/F('3.141592653589793'),a+b/F('3.141592653589794'))
E=upper(32); print('mean sqrtc',float(E))
hi=F('3.141592653589794')
C=16*hi*F(1773,1000)*(hi/4)/120
Z=C*(hi**2/32*E**2-g*g)
assert F(0)<Z<F('.086697')
a=run_path(str(p/'ht_mixed_K5_EA_prefix7_readback_20261222.py'))
old_k0=(a['aL'][0]-a['eU'][0])/120
L=F('-.194192')-old_k0-Z
assert L>F('-.125159')
print('whole k0 magnitude lower-side cap',float(Z),'whole signed lower endpoint',float(L))
