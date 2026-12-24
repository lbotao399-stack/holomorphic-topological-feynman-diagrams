
from fractions import Fraction as F
from math import comb
from functools import lru_cache
import sympy as s
R=lambda a:s.Rational(str(a))
Q,Y,Z,U,K,W,m=s.symbols('q y z u k w m')
A=(1-Z)*(16*Q**2-12*Q*Z**2-36*Q*Z-24*Q+7*(Z+1)**3)
B=-24*Q**2*Z**3-40*Q**2*Z**2+16*Q**2*Z+14*Q*Z**4+46*Q*Z**3+34*Q*Z**2+2*Q*Z-7*Z**4-20*Z**3-18*Z**2-4*Z+1
S=s.Poly(s.cancel((A+B*m).subs(Z,2*Q-1+2*(1-Q)*Y)/(4*(1-Q)**2)),Q,Y,m)
assert s.cancel((4*(1-Q)**2*S.as_expr()).subs(Y,(Z-(2*Q-1))/(2*(1-Q)))-(A+B*m))==0
scale=10**34
@lru_cache(None)
def m_endpoint(q):
 assert 0<=q<1
 if q==0:return F(1,2),F(1,2)
 n=0;l=h=scale;L0=H0=L1=H1=0
 while True:
  L0+=l;H0+=h
  L1+=l*(2*n+1)//(2*n+2)
  H1+=(h*(2*n+1)+2*n+1)//(2*n+2)
  if h*q/(1-q)<=F(scale,10**21):
   tail=h*q/(1-q)
   return F(L1)/(H0+tail),(H1+tail)/L0
  aa=(2*n+1)**2*q.numerator;bb=4*(n+1)**2*q.denominator
  l=l*aa//bb; h=(h*aa+bb-1)//bb
  n+=1
  assert n<40000
@lru_cache(None)
def matrix(d,l,h):
 return [[sum(F(comb(k,j)*comb(i,j),comb(d,j))*l**(k-j)*(h-l)**j for j in range(min(i,k)+1)) for k in range(d+1)] for i in range(d+1)]
def tensor(P,intervals,degree=None):
 deg=tuple(map(int,P.degree_list())) if degree is None else degree
 terms=[(tuple(map(int,j)),F(v)) for j,v in P.terms()]
 mats=[matrix(d,*J) for d,J in zip(deg,intervals)]
 if len(deg)!=2:raise ValueError
 return [sum(v*mats[0][i][a]*mats[1][j][b] for (a,b),v in terms) for i in range(deg[0]+1) for j in range(deg[1]+1)]
def bounds(coeffs):return min(coeffs),max(coeffs)
def tup(a,b):return F(str(a)),F(str(b))
def poly(a,p,q):return s.Poly(s.expand(a),p,q)
def quartic_bound(qr,yr):
 m1,m2=m_endpoint(qr[0])[0],m_endpoint(qr[1])[1]
 lo=min(min(tensor(poly(S.as_expr().subs(m,R(mval)),Q,Y),(qr,yr))) for mval in (m1,m2))
 return lo
def cert(qp,denp,nump,label,maxlevel=12):
 G=max(denp.degree(K),nump.degree(K)),max(denp.degree(U),nump.degree(U))
 cells=0; margins=[]
 def doit(kr,ur,depth):
  nonlocal cells
  bb=(kr,ur)
  qc=bounds(tensor(qp,bb))
  den=tensor(denp,bb,G);num=tensor(nump,bb,G)
  assert min(den)>0
  cL,cH=bounds([a/b for a,b in zip(num,den)])
  assert cL>0
  yy=1-1/(2*cL),1-1/(2*cH)
  ll=quartic_bound(qc,yy)
  if ll>0:
   cells+=1;margins.append(ll);return
  assert depth<maxlevel,(label,bb,float(ll),tuple(map(float,qc)),tuple(map(float,yy)))
  j=depth%3
  rr=ur if j==2 else kr
  l,h=rr;mid=(l+h)/2
  for part in [(l,mid),(mid,h)]:
   if j==2:doit(kr,part,depth+1)
   else:doit(part,ur,depth+1)
 doit(tup(-1,1),tup(-1,1),0)
 print(label,cells,float(min(margins)),flush=True)
BOX=[
(.892,.920,.87470,.89510,.0015,[]),
(.920,.943,.89510,.91555,.00165,[]),
(.943,.960,.91555,.93405,.0007,[]),
(.960,.973,.93405,.95110,.00045,[-.00030]),
(.973,.982,.95110,.96472,.00014,[-.00023]),
(.982,.988,.96472,.97500,.000055,[-.00012]),
(.988,.9915,.97500,.98155,.000027,[-.00005]),
(.9915,.9935,.98155,.985510,.000008,[-.00002064,-.00000195,.00000525,-.00000494]),
(.9935,.99615,.985510,.99105,.000004,[-.00004775,-.000002044,.000000144,-.000000013,.000001867])]

for tl,th,zl,zh,w,cur in BOX:
 k0=R(tl)/(1+R(tl)); k1=R(th)/(1+R(th))
 kc=(k0+k1)/2+(k1-k0)*K/2
 zc=(R(zl)+R(zh))/2+(R(zh)-R(zl))*K/2+(1-K*K)*sum(R(x)*K**i for i,x in enumerate(cur))+R(w)*U
 qpoly=poly((1+zc)*kc,K,U);dn=poly(1-zc,K,U);nm=poly(1-2*kc+kc*(1-zc),K,U)
 cert(qpoly,dn,nm,(tl,th))
print('complete direct late old-arm positive finite part',flush=True)
