from fractions import Fraction as F
from functools import cache
from math import factorial,isqrt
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
for i in range(100*G):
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
def sqrtlo(x):
 m=10**14
 return F(isqrt(x.numerator*m*m//x.denominator),m)
def sqrthi(x):return sqrtlo(x)+F(1,10**14)
@cache
def sc(x):
 return max(F(1),(elo(x)-ehi(-x))/(2*x)) if x else F(1)
def evalN(T):
 sm=sn=0; dd=10**15; mass=F(0); mn=F(0)
 cuts=[F(i,20) for i in range(121)]+[F(6)+F(i,4) for i in range(1,25)]+[F(12)+F(i,2) for i in range(1,25)]
 for rl,ru in zip(cuts,cuts[1:]):
  sm=sn=0
  for k in range(T):
   tl=F(k,T);tu=F(k+1,T)
   for l in range(T):
    sl=F(l,T);su=F(l+1,T)
    v0=sin2(sl);v1=sin2(su)
    pu=ru*(1-tl*tl)
    qu=ru*(1-(1-tu*tu)*v0)
    du=ru*(1-(1-tu*tu)*(1-v1))
    dl=rl*(1-(1-tl*tl)*(1-v0))
    a=ru*(1+(1-tl*tl)*(1-v0))/2
    A=ch(a); M=ch(du)
    if A<=F(9,4): score=A-1
    else:
      C=ch(du/2)
      def clip(c):return max(F(1),min(C,c))
      d0=clip((A+sqrtlo(A*A+9))/6)
      d1=clip((A+sqrthi(A*A+9))/6)
      score=A*(2*d1*d1-1)-(4*d0**3-3*d0)
    j=min(F(2,15)+(1-elo(-2*du))/10,F(22,7)*(F(1,16)-elo(-2*du)/64))
    vals=(1-elo(-2*pu))*(1-elo(-2*qu))*(ehi(du/2)-elo(-3*du/2))/8
    score_neg=ch(3*du/2)-(elo(du)+elo(-du))/2
    denom=sqrtlo(sc(rl)*sc(rl*tl*tl)*sc(rl*(1-tu*tu)*v0)*sc(rl*(1-tu*tu)*(1-v1)))
    common=ehi(-2*rl)*vals*j*2/(1+sl*sl)/denom
    sm+=cei(common*score*dd);sn+=cei(common*score_neg*dd)
  mass+=F(sm,dd)*(ru-rl)/T**2
  mn+=F(sn,dd)*(ru-rl)/T**2
 scale=6*F(1773,1000)*F(32,120)
 return mass*scale,mn*scale
def remainder(R, sign):
 def ga(n):return factorial(n)*ehi(F(-R))*sum((F(R**l,factorial(l)) for l in range(n+1)),F(0))
 coeff=6*F(1773,1000)*F(32,120)*F(22,14)/16*F(22,112)
 if sign<0: coeff*=F(5,4)
 return coeff*(ga(2)+4*ga(3)+4*ga(4))
if __name__=='__main__':
 T=18
 P,M=evalN(T)
 # Rational outer cap on sqrt(2/3) obtained from exact star moment and Jensen.
 scale=F(817,1000); assert scale**2>F(2,3)
 hi1=scale*(P+remainder(24,1)); lo1=-scale*(M+remainder(24,-1))
 assert hi1<F('.004917') and lo1>F('-.017760')
 S=run_path(str(Path(__file__).resolve().parent/'ht_mixed_K5_EA_whole_k2_Haar_side_cubature.py'),run_name='k2')
 P2,M2=S['evalN'](6,96,12)
 hi2=scale*(P2+S['remainder'](6,1));lo2=-scale*(M2+S['remainder'](6,-1))
 z=run_path(str(Path(__file__).resolve().parent/'ht_mixed_K5_EA_retained_jacobian_angular_finite_prefix.py'))
 aL=z['aL'];aU=z['aU'];eL=z['eL'];eU=z['eU'];w=z['w']
 a0=min(aU[0],z['A']-sum(aL[1:]))
 L=w(0)*(aL[0]-eU[0])+max(lo1,w(1)*(aL[1]-eU[1]))+lo2
 U=w(0)*(a0-eL[0])+hi1+hi2
 for k in range(3,7):
  L+=max(w(k)*(aL[k]-eU[k]),-scale*z['b'](k,-1))
  U+=scale*z['b'](k,1)
 L-=z['H']['cap'](7);U+=z['H']['cap'](7)
 print('true k1',float(lo1),float(hi1),'true k2',float(lo2),float(hi2))
 print('actual whole interval',float(L),float(U))
