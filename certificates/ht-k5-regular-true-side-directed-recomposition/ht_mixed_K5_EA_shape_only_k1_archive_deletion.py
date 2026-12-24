from pathlib import Path
from runpy import run_path
from fractions import Fraction as F
from hashlib import sha256
p=Path(__file__).resolve().parent
prior=p/'ht_mixed_K5_EA_whole_k1_refined_Haar_sides.py'
assert sha256(prior.read_bytes()).hexdigest()=='31a67092c990b6fd231a2e5a50e7d3c16802f95be9705e2a76b3920d1d14d886'
z=run_path(str(prior),run_name='k1_pinned')
elo,ehi,ch,sc,rootlo,rootup,ceil=(z[k] for k in ('elo','ehi','ch','sc','sqrtlo','sqrthi','cei'))
T=18
cuts=[F(i,20) for i in range(121)]+[F(6)+F(i,4) for i in range(1,25)]+[F(12)+F(i,2) for i in range(1,25)]
mass=F(0);count=0;ran=set();dd=10**15
for idx,(rl,ru) in enumerate(zip(cuts,cuts[1:])):
 sm=0
 for k in range(T):
  tl=F(k,T);tu=F(k+1,T)
  for l in range(T):
   sl=F(l,T);su=F(l+1,T)
   v0=z['sin2'](sl);v1=z['sin2'](su)
   pu=ru*(1-tl*tl)
   qu=ru*(1-(1-tu*tu)*v0)
   du=ru*(1-(1-tu*tu)*(1-v1))
   pl=rl*(1-tu*tu)
   ql=rl*(1-(1-tl*tl)*v1)
   dl=rl*(1-(1-tl*tl)*(1-v0))
   mx=max(pu,qu,du);mn=min(pl,ql,dl)
   if F(5,2)*mx-2*mn>F(2,3): continue
   count+=1;ran.add(idx)
   a=ru*(1+(1-tl*tl)*(1-v0))/2
   A=ch(a)
   if A<=F(9,4): score=A-1
   else:
    C=ch(du/2)
    def clip(c):return max(F(1),min(C,c))
    d0=clip((A+rootlo(A*A+9))/6)
    d1=clip((A+rootup(A*A+9))/6)
    score=A*(2*d1*d1-1)-(4*d0**3-3*d0)
   j=min(F(2,15)+(1-elo(-2*du))/10,F(22,7)*(F(1,16)-elo(-2*du)/64))
   vals=(1-elo(-2*pu))*(1-elo(-2*qu))*(ehi(du/2)-elo(-3*du/2))/8
   denom=rootlo(sc(rl)*sc(rl*tl*tl)*sc(rl*(1-tu*tu)*v0)*sc(rl*(1-tu*tu)*(1-v1)))
   common=ehi(-2*rl)*vals*j*2/(1+sl*sl)/denom
   sm+=ceil(common*score*dd)
 mass+=F(sm,dd)*(ru-rl)/T**2
rem=mass*6*F(1773,1000)*F(32,120)*F(817,1000)
assert (count,len(ran))==(2198,21) and F('.000016')<rem<F('.000016001')
assert F('.013849')-rem<F('.013833')
print('old exact selected rectangles',count, 'radial slabs',len(ran),'debit',float(rem))
print('whole upper outward repr',float(F('.013849')-rem))
