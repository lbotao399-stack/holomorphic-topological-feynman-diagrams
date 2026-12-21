from fractions import Fraction as F
from itertools import product
from math import isqrt
import sys
R=[tuple(map(int,l.split())) for l in open(sys.argv[1])]
rows=[(r[:8]+(r[0]+r[2]+r[6]-6,),abs(r[-1])) for r in R]
D=1<<44; B=F(99,140)
assert B*B>=F(1,2)
def ceil_r(v):return (v*D).__ceil__()
def ru(n):return F(n,D)
def ceil_m(a,b):return (a*b+D-1)//D
def root(x,up,p=10**36):
 n=x*p*p
 return F(isqrt(n.numerator//n.denominator)+int(up),p)
def combs(f):
 pows=[]
 for x in f:
  q=ceil_r(x);a=[D]
  for _ in range(12):a.append(ceil_m(a[-1],q))
  pows.append(a)
 return pows
def coeff(f,override=None,order=None):
 P=combs(f); total=0
 if override is None:
  for k,c in rows:
   v=D
   for p,h in zip(P,k):v=ceil_m(v,p[h])
   total+=c*v
  return ru(total)
 Q={i:combs([x])[0] for i,x in override.items()}
 for k,c in rows:
  e=5; t={}
  for i in order:t[i]=min(k[i],e);e-=t[i]
  assert e==0
  v=D
  for j,(p,h) in enumerate(zip(P,k)):
   m=t.get(j,0);v=ceil_m(v,p[h-m])
   if m:v=ceil_m(v,Q[j][m])
  total+=c*v
 return ru(total)
def invrt_int(box,coef,sel):
 # s=1-w,t=1/2-L,p=1-|D|. Cell lower corner in these variables.
 w,L,d=box; lengths=tuple(b-a for a,b in box)
 offset=coef[0]*(1-w[1])+coef[1]*(F(1,2)-L[1])+coef[2]*(1-max(map(abs,d)))
 inc=tuple(c*h for c,h in zip(coef,lengths))
 assert all(x>0 for x in inc)
 n=F(0)
 for k in product((0,1),repeat=3):
  a=offset+sum(i*j for i,j in zip(k,inc));s=(-1)**(3-sum(k))
  n+=s*a*a*root(a,s>0)
 return F(8,15)*n/(coef[0]*coef[1]*coef[2])
def ds(L):
 a,b=L
 return (F(0) if a<=0<=b else min(a*a,b*b),max(a*a,b*b))
def ub(box):
 w,L,d=box; d2,DD2=ds(d); dm=max(map(abs,d));vol=(w[1]-w[0])*(L[1]-L[0])*(d[1]-d[0])
 ur2=DD2+(1-L[0]*(1-DD2))**2
 ur_l=d2+(1-L[1]*(1-d2))**2
 vl=1-2*L[1]+L[0]*(1-w[1])+w[0]*L[0]**2*(1-DD2)
 vh=1-2*L[0]+L[1]*(1-w[0])+w[1]*L[1]**2*(1-d2)
 vr2=(L[1]*dm*(1-w[0]))**2+vh*vh
 vr_l=(L[0]*(1-w[1]))**2*d2+vl*vl
 U=root(ur2,1);V=root(vr2,1)
 f=(1+d[1],B,1-d[0],1-w[0]*L[0]*(1+d[0]),B*(1-w[0]),1-w[0]*L[0]*(1-d[1]),U,V,L[1])
 weight=4*w[1]**3*root(w[1],1)*L[1]*root(L[1],1)
 cand=[]
 if vr_l>0:
  den=root(root((ur_l*vr_l)**11,0,10**75),0,10**35)
  assert den>0
  cand.append(vol*weight*coeff(f)/den)
 if w[0]>=F(1,2) and L[0]>=F(1,4) and (d[0]>=F(1,2) or d[1]<=-F(1,2)):
  ad=min(map(abs,d))
  S=(L[0],F(2),w[0]*L[0]**2*(1+ad))
  C=max(F(1),1/S[0],F(1,2)/S[2])
  k0=3 if d[0]>=0 else 5
  wgt={k0:C,4:B/S[0],7:C}
  order=sorted(wgt,key=lambda j:wgt[j]/f[j])
  den=root(root(ur_l**11,0,10**70),0,10**35)
  assert den>0
  cand.append(weight*coeff(f,wgt,order)*invrt_int(box,S,k0)/den)
 assert cand
 return min(cand)
n=int(sys.argv[2]);a=0
axis=[[(F(j,n),F(j+1,n)) for j in range(n)],[(F(j,2*n),F(j+1,2*n)) for j in range(n)],[(F(2*j-n,n),F(2*(j+1)-n,n)) for j in range(n)]]
for box in product(*axis):
 a+= (ub(box)*10**8).__ceil__()
print('exact folded upper raw envelope',a,'/1e8 from',n**3,'cells',flush=True)
if n==16:assert a==60502888718
if n==8:assert a==2411866761096
