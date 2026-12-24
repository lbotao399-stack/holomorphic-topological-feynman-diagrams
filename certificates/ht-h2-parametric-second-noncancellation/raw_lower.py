from fractions import Fraction as F
from itertools import product
from math import isqrt
import sys
R=[tuple(map(int,l.split())) for l in open(sys.argv[1])]
rows=[(r[:8],abs(r[-1])) for r in R]
PREC=1<<44; B=F(99,140)
assert B*B>=F(1,2)
def ceil_r(v):return (v*PREC).__ceil__()
def ru(n):return F(n,PREC)
def ceil_m(a,b):return (a*b+PREC-1)//PREC
def root(x,up,p=10**36):
 n=x*p*p
 return F(isqrt(n.numerator//n.denominator)+int(up),p)
def combs(f):
 pows=[]
 for x in f:
  q=ceil_r(x);a=[PREC]
  for _ in range(12):a.append(ceil_m(a[-1],q))
  pows.append(a)
 return pows
def coeff(f,override=None,order=None):
 P=combs(f); total=0
 if override is None:
  for k,c in rows:
   v=PREC
   for p,h in zip(P,k):v=ceil_m(v,p[h])
   total+=c*v
  return ru(total)
 Q={i:combs([x])[0] for i,x in override.items()}
 for k,c in rows:
  e=5; t={}
  for i in order:t[i]=min(k[i],e);e-=t[i]
  assert e==0
  v=PREC
  for j,(p,h) in enumerate(zip(P,k)):
   m=t.get(j,0);v=ceil_m(v,p[h-m])
   if m:v=ceil_m(v,Q[j][m])
  total+=c*v
 return ru(total)
def neg(x):return (-x[1],-x[0])
def add(x,y):return x[0]+y[0],x[1]+y[1]
def times(x,y):
 q=[a*b for a in x for b in y]
 return min(q),max(q)
def c(a):return (F(a),F(a))
def ds(x):
 a,b=x
 return F(0) if a<=0<=b else min(a*a,b*b),max(a*a,b*b)
def absmax(x):return max(map(abs,x))
def uv(m,r,D,E):
 re=times(r,E)
 D2=ds(D)
 Ure=times(D,add(c(1),re));Uim=neg(add(E,times(r,D2)))
 Vre=neg(times(D,add(c(1),neg(times(m,add(c(1),re))))))
 Vim=add(times(add(c(1),neg(m)),E),neg(times(times(m,r),D2)))
 return ds(Ure)[0]+ds(Uim)[0],ds(Vre)[0]+ds(Vim)[0],root(ds(Ure)[1]+ds(Uim)[1],1),root(ds(Vre)[1]+ds(Vim)[1],1)
def quadr(a,b):
 a=[ceil_r(q) for q in a];b=[ceil_r(q) for q in b];P=[]
 for A,B0 in zip(a,b):
  U=[(PREC,0,0)]
  for _ in range(12):
   x,y,z=U[-1];U.append((ceil_m(x,A),ceil_m(y,A)+ceil_m(x,B0),ceil_m(z,A)+ceil_m(y,B0)))
  P.append(U)
 val=0
 for K,n in rows:
  x,y,z=PREC,0,0
  for ps,k in zip(P,K):
   A,B0,C=ps[k]
   x,y,z=ceil_m(x,A),ceil_m(y,A)+ceil_m(x,B0),ceil_m(z,A)+ceil_m(y,B0)+ceil_m(x,C)
  val+=n*z
 return ru(val)
def star_den(U,V):
 z=root(root((U*V)**11,0,10**75),0,10**35)
 assert z>0
 return z
def wmax(m):return 4*m[1]**3*root(m[1],1)
def core(m,r,D,E):
 U,V,_,_=uv(m,r,D,E)
 den=star_den(max(U,F(1,4)),max(V,F(1,16)))
 # A_i = max frozen modulus on 0<=s<=r_hi; B_i = max frozen slope.
 R=(F(0),r[1]);d=times(R,D);e=times(R,E)
 _,_,US,VS=uv(m,R,D,E)
 A=(1+d[1],B*(1+e[1]),1-d[0],1-m[0]*(1+d[0]),B*(1-m[0]*(1+e[0])),1-m[0]*(1-d[1]),US,VS)
 # D,E are actual unit angular factors D_n,E_n.
 X=absmax(D);Y=absmax(E);S=X*root(X*X+Y*Y,1)
 q=(X,B*Y,X,m[1]*X,B*m[1]*Y,m[1]*X,S,m[1]*S)
 return wmax(m)*quadr(A,q)/den
def inv_power(box,coef,offset):
 dims=[i for i,t in enumerate(coef) if t]
 active=[coef[j]*(box[j][1]-box[j][0]) for j in dims]
 v=F(0);n=len(active)
 for q in product((0,1),repeat=n):
  s=offset+sum(x*y for x,y in zip(q,active));sign=(-1)**(n-sum(q))
  v+=sign*s**(n-1)*root(s,sign>0)
 mult=F(2**n,1)
 for j in range(1,2*n,2):mult/=j
 for t in coef:
  if t:mult/=t
 for j in range(len(coef)):
  if j not in dims:mult*=box[j][1]-box[j][0]
 return mult*v
def off(m,r,j,kind,sg):
 s=c(sg)
 D,E=(s,j) if kind=='D' else (j,s)
 U,V,us,vs=uv(m,r,D,E)
 d=times(r,D);e=times(r,E)
 amin=F(0) if d[0]<=0<=d[1] else min(map(abs,d))
 amax=absmax(d); pl,ph=1-amax,1-amin
 A=(1+d[1],B*(1+e[1]),1-d[0],1-m[0]*(1+d[0]),B*(1-m[0]*(1+e[0])),1-m[0]*(1-d[1]),us,vs)
 al,be=F(12,13),F(5,13)
 cb=(be*(2-ph),al*amin-be)
 cd=(al*amin+be,be*m[0]*(2-ph),al*amin*m[0]-be*(1-m[0]))
 if cb[1]>=0:U=max(U,((cb[0]*pl+cb[1]*(1+e[0]))/r[1])**2)
 if cd[2]>=0:V=max(V,((cd[0]*(1-2*m[1])+cd[1]*pl+cd[2]*(1-e[1]))/r[1])**2)
 box=(m,r,j);vol=(m[1]-m[0])*(r[1]-r[0])*(j[1]-j[0])
 opts=[];w=wmax(m)/r[0]**2
 if U>0 and V>0:opts.append(vol*w*coeff(A)/star_den(U,V))
 # Affine-offset source/denominator weight near either rim. Cases away from the
 # selected sign or with a zero linear coefficient use the ordinary bound.
 if amin>=F(1,2) and e[1]<=0 and cb[1]>0 and V>0:
  c0,c1=cb
  cf=(F(0),c0+c1,r[0]*(c1 if kind=='D' else c0))
  offset=cf[1]*(1-r[1])+cf[2]*(1-absmax(j))
  if kind=='D':
   Pc=1/cf[1];Qc=max(Pc,r[1]/cf[2])
  else:
   Qc=1/cf[1];Pc=max(Qc,r[1]/cf[2])
  idx=0 if d[1]<=0 else 2
  override={idx:Pc,1:B*Qc,6:2*(Pc+Qc)/r[0]}
  val=coeff(A,override,sorted(override,key=lambda z:override[z]/A[z]))
  opts.append(w*val*inv_power(box,cf,offset)/star_den(F(1),V))
 if amin>=F(1,2) and e[0]>=0 and cd[2]>0 and U>0:
  c0,c1,c2=cd
  cf=(2*c0,c1+c2,r[0]*(c2 if kind=='D' else c1))
  offset=cf[0]*(F(1,2)-m[1])+cf[1]*(1-r[1])+cf[2]*(1-absmax(j))
  if kind=='D':
   Pc=1/cf[1];Qc=max(Pc,r[1]/cf[2])
  else:
   Qc=1/cf[1];Pc=max(Qc,r[1]/cf[2])
  S=2/cf[0];idx=3 if d[0]>=0 else 5
  override={idx:S+m[1]*Pc,4:B*(S+m[1]*Qc),7:(2*S+Pc+Qc)/r[0]}
  val=coeff(A,override,sorted(override,key=lambda z:override[z]/A[z]))
  opts.append(w*val*inv_power(box,cf,offset)/star_den(U,F(1)))
 assert opts,box
 return min(opts)
mode=sys.argv[2];n=int(sys.argv[3]);S=10**8;total=0
for kind,sg in product(('D','E'),(-1,1)):
 q=0
 for a,i,k in product(range(n),repeat=3):
  m=(F(a,2*n),F(a+1,2*n));j=(F(2*k-n,n),F(2*(k+1)-n,n))
  r=(F(i,2*n),F(i+1,2*n)) if mode=='core' else (F(n+i,2*n),F(n+i+1,2*n))
  if mode=='core':
   D,E=(c(sg),j) if kind=='D' else (j,c(sg))
   p=core(m,r,D,E)*(m[1]-m[0])*(r[1]-r[0])*(j[1]-j[0])
  else:p=off(m,r,j,kind,sg)
  q+=(S*p).__ceil__()
 print(mode,kind,sg,q,flush=True)
 total+=q
print('TOTAL',mode,total,'/1e8',n,flush=True)
if n==6:assert total==(341337491855970 if mode=='core' else 591790034160389)
