from fractions import Fraction as F
from functools import cache
from math import factorial
from pathlib import Path
from runpy import run_path
D=10**24; G=512
h=F(1,G)
ea=sum(h**i/factorial(i) for i in range(12))
eb=ea+h**12/factorial(12)/(1-h/13)
floor=lambda q: q.numerator//q.denominator
cei=lambda q: -floor(-q)
aa=floor(ea*D);bb=cei(eb*D)
lo=[D];hi=[D]
for i in range(30*G):
 lo.append(lo[-1]*aa//D);hi.append((hi[-1]*bb+D-1)//D)
@cache
def elo(x):
 if x<0: return 1/ehi(-x)
 return F(lo[floor(x*G)],D)
@cache
def ehi(x):
 if x<0:return 1/elo(-x)
 return F(hi[cei(x*G)],D)
def ch(x):return (ehi(x)+ehi(-x))/2
def sin2(x):return (2*x/(1+x*x))**2
def evalN(R,N,T):
 sm=sn=0
 # use integer 10^-15 upward floor-safe accumulation on each rational cell
 dd=10**15
 for i in range(N):
  rl=F(R*i,N);ru=F(R*(i+1),N)
  for k in range(T):
   tl=F(k,T);tu=F(k+1,T)
   for l in range(T):
    sl=F(l,T);su=F(l+1,T)
    v0=sin2(sl);v1=sin2(su)
    pu=ru*(1-tl*tl)
    qu=ru*(1-(1-tu*tu)*v0)
    du=ru*(1-(1-tu*tu)*(1-v1))
    # P+Q=2r-D; combine the actual shape.
    a=ru*(1+(1-tl*tl)*(1-v0))/2
    A=ch(a); M=ch(du)
    score=A-1+max(F(0),A-F(9,4))*(M-1)
    j=F(2,35)+(1-elo(-2*du))/14
    vals=(1-elo(-2*pu))*(1-elo(-2*qu))*(ehi(du/2)-elo(-3*du/2))/8
    score_neg=ch(3*du/2)-(elo(du)+elo(-du))/2
    common=ehi(-4*rl)*vals*j*2/(1+sl*sl)
    sm+=cei(common*score*dd); sn+=cei(common*score_neg*dd)
 # shape prefactor 16pi, 128sqrtpi*3/(1024pi), mode 3^5/120
 scale=F(R,N*T*T)*6*F(1773,1000)*F(243,120)/dd
 return sm*scale,sn*scale
def remainder(R, sign):
 b=F(3,2); x=2*b*R
 def Q(n):return ehi(-x)*sum((x**l/factorial(l) for l in range(n)),F(0))
 X=F(1773,1000)*F(45,112)*F(22,7)
 ratio=F(4,9)*F(76,165) if sign>0 else F(5,9)
 C=ratio*F(9,32)*F(8,15)*X*243/120
 return C*(F(40,35)/b**6*Q(6)+F(60,5)/b**7*Q(7))
if __name__=='__main__':
 R=6; N=96; T=12
 P,M=evalN(R,N,T)
 hi=P+remainder(R,1); lo=-M-remainder(R,-1)
 assert lo>F('-.004185') and hi<F('.001738')
 print('actual regular k2',float(lo),float(hi),'cells',N*T*T)
 z=run_path(str(Path(__file__).resolve().parent/'ht_mixed_K5_EA_retained_jacobian_angular_finite_prefix.py'))
 aL=z['aL'];aU=z['aU'];eL=z['eL'];eU=z['eU'];x=aL[:];rem=z['A']-sum(x);w=z['w']
 for k in (1,0):
  d=min(rem,aU[k]-x[k]);assert d>=0
  x[k]+=d;rem-=d
 U=sum(w(k)*(x[k]-eL[k]) for k in range(2))+hi+sum(z['b'](k,1) for k in range(3,7))+z['H']['cap'](7)
 L=sum(max(w(k)*(aL[k]-eU[k]),-z['b'](k,-1)) if k else w(k)*(aL[k]-eU[k]) for k in (0,1,3,4,5,6))+lo-z['H']['cap'](7)
 assert L>F('-.213510') and U<F('.015745')
 print('whole recomposition',float(L),float(U))
