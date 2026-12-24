
from fractions import Fraction as F
import json,hashlib,base64,lzma,sys
from math import prod,isqrt
v=json.load(open(sys.argv[1]))
assert hashlib.sha256(json.dumps(v,sort_keys=True,separators=(',',':')).encode()).hexdigest()=='e0c19f627cfe9cfad3f45506bf401ee4d0518b16a60e3b9ed2d5a092999123e8'
A,D=[[int(v[k][int(f'{i:04b}'[::-1],2)]) for i in range(16)] for k in ('a','d')]
assert min(A+D)>0
def inds(i,s):return tuple(i//s**(3-k)%s for k in range(4))
def idx(x,s):return ((x[0]*s+x[1])*s+x[2])*s+x[3]
def conv(P,n,Q): 
 m=n+1;R=[0]*m**4; o=[idx(inds(i,2),m) for i in range(16)]
 for i,v in enumerate(P):
  if v:
   p=idx(inds(i,n),m)
   for k,w in enumerate(Q):R[p+o[k]]+=v*w
 return R
def envelope(P,deg,aexp,dexp,mult):
 assert aexp+dexp==deg+2
 den=[1];s=1
 for i in range(aexp+dexp):
  den=conv(den,s,A if i<aexp else D);s+=1
 assert min(den)>0 and len(den)==(deg+3)**4
 dims=[deg+1]*4;num=list(map(abs,P));pw=[81,18,1]
 for axis in range(4):
  sd=prod(dims[axis+1:]);f=sd*dims[axis];g=f+2*sd
  out=[0]*(len(num)//f*g)
  for i in range(len(num)//f):
   for j in range(f):
    v=num[i*f+j]
    if v:
     for k,c in enumerate(pw):out[i*g+j+k*sd]+=c*v
  num=out;dims[axis]+=2
 m=max((F(v,w) for v,w in zip(num,den)))
 astar=min(a*9**sum(inds(i,2)) for i,a in enumerate(A))
 return m*abs(mult)/ (9**8*isqrt(astar))




from math import floor
def getlayers():
 for i in range(7):
  assert sys.stdin.readline().strip()==f'U{i}'
  e=[]
  for row in sys.stdin:
   if row.strip()=='END':break
   e.append(row.strip())
  m=manifest[f'U{i}']; xz=base64.b64decode(''.join(e),validate=True);raw=lzma.decompress(xz)
  assert hashlib.sha256(xz).hexdigest()==m['xz_sha256'] and hashlib.sha256(raw).hexdigest()==m['raw_sha256']
  j=json.loads(raw);assert j['theta_power']==i and j['active_degree']==6 and len(j['T'])==2401
  yield list(map(int,j['T']))
manifest=json.load(open(sys.argv[2]))['files']
U=list(getlayers())



import re
from pathlib import Path
import sympy as P
raw=Path(sys.argv[3]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=="f4cc83763ca8d5dae11f86e8370c02f803ff8eb0b0a8cf563ffb606bb63a7761"
src=json.loads(re.search(r"const input=(\{.*?\});",raw.decode()).group(1))
C=P.Matrix(src['C']); IE=set(src['I']); E=0;J=14;active=[2,3,7,12]
G=P.zeros(8)
for j in range(17):
 if j in (E,J):continue
 wt=-1 if j in active else (1000 if j in IE or j==16 else 1)
 G+=wt*C[:,j]*C[:,j].T
X=C[:,active+[E]]*P.diag(1,-1,1,-1,1);K=(X.T*G.inv()*X).inv()
assert min(K)>0
D=[[F(int(K[i,j].p),int(K[i,j].q)) for j in range(4)] for i in range(4)]
from math import comb
def conv(A,B,n):
 R=[F(0)]*(n+1)
 for i,c in enumerate(A):
  for j,d in enumerate(B):
   if i+j<=n:R[i+j]+=c*d
 return R
def shift(A,t,n):
 return [sum(c*comb(j,i)*t**(j-i) for j,c in enumerate(A) if j>=i) for i in range(n+1)]
def binpoly(A,p,n=6):
 assert A[0]>0
 E=[F(0)]+[x/A[0] for x in A[1:]];L=[F(1)]+[F(0)]*n;R=L[:];b=F(1)
 for k in range(1,n+1):
  L=conv(L,E,n);b*= (p-(k-1))/k
  R=[x+b*y for x,y in zip(R,L)]
 return R
def ad(key,s):
 out=[F(0)]*5
 for j in range(16):
  n=j.bit_count()
  coef=sum((-1)**(j^k).bit_count()*int(v[key][15-k]) for k in range(16) if k&~j==0)
  out[n]+=coef*prod(s[i] for i in range(4) if j>>i&1)
 return out

from math import lcm
def rawnum(s):
 B=lcm(*(v.denominator for v in s)); AA=[int(v*B) for v in s]
 bases=[[[comb(e,i)*(-1)**i*x**(6-e+i) for i in range(e+1)] for e in range(7)] for x in AA]
 out=[0]*30
 def cint(a,b):
  R=[0]*(len(a)+len(b)-1)
  for j,u in enumerate(a):
   for k,v in enumerate(b):R[j+k]+=u*v
  return R
 for n,z in enumerate(U[0]):
  if not z:continue
  e=inds(n,7);offset=29-sum(e)
  p=[z]
  for j,k in enumerate(e):p=cint(p,bases[j][k])
  for j,v in enumerate(p):out[offset+j]+=v
 return [F(x,B**max(0,k-5)) for k,x in enumerate(out)]

from math import factorial,lcm
T=P.symbols('T')
def pol(c):return P.Poly(c,T,domain=P.ZZ)
Z0=pol(0);Z1=pol(1)
KDEN=lcm(*(u.denominator for row in D for u in row))
ll=[pol(sum(int(D[i][j]*KDEN) for j in (0,2,3))+int(D[i][1]*KDEN)*T) for i in range(4)]
ww=[pol(x*KDEN) for x in (1,T,1,1)]
def jmul(A,B,n=6,zero=0):
 R=[zero]*(n+1)
 for j,a in enumerate(A):
  for k,b in enumerate(B[:n+1-j]):R[j+k]+=a*b
 return R
def jp(A,n,unit=1,zero=0):
 R=[unit]
 for _ in range(n):R=jmul(R,A,zero=zero)
 return R
def scale(a,c):return [x*c for x in a]
def add(a,b):return [x+y for x,y in zip(a,b)]
def at(k):
 l=[int(x.eval(k)) for x in ll];w=[int(x.eval(k)) for x in ww]
 bs=[[jmul(jp([-w[i],w[i]],6-e),jp([l[i]+w[i],-w[i]],e)) for e in range(7)] for i in range(4)]
 R=[0]*7
 for j,c in enumerate(U[0]):
  if c:
   e=inds(j,7);t=[c]
   for i,k in enumerate(e):t=jmul(t,bs[i][k])
   R=add(R,t)
 return jmul(R,jp([-1,1],5))
def interpolate(values,N=24):
 out=Z0;basis=Z1
 for j in range(N+1):
  out+=basis*values[0]*(factorial(N)//factorial(j))
  values=[b-a for a,b in zip(values,values[1:])]
  basis*=pol(T-j)
 return out
rows=[at(k) for k in range(26)]
N0=[interpolate([row[j] for row in rows[:25]]) for j in range(7)]
assert [int(p.eval(25)) for p in N0]==[factorial(24)*x for x in rows[25]]
def rawj(key):
 R=[Z0]*7
 for m in range(16):
  val=int(v[key][m]);poly=[pol(val)]
  for k in range(4):
   v0=[ll[k]+ww[k],-ww[k]] if m>>k&1 else [-ww[k],ww[k]]
   poly=jmul(poly,v0,zero=Z0)
  R=add(R,poly)
 return R
A=rawj('a');D0=rawj('d');assert D0[0].is_zero
B=D0[1:]+[Z0]
def bin_scaled(A,p):
 # Sum binomial*(A0)^6*(nonconstant/A0)^m.
 f=F(1);R=[Z0]*7;W=[Z1]+[Z0]*6;fac=2**6*factorial(6);E=[Z0]+A[1:]
 for j in range(7):
  c=f*fac;assert c.denominator==1
  R=add(R,scale(W,A[0]**(6-j)*int(c)))
  W=jmul(W,E,zero=Z0)
  f*= (p-j)/F(j+1)
 return R
AA=bin_scaled(A,-F(3,2)); BB=bin_scaled(B,-F(7))
P6=jmul(jmul(N0,AA,zero=Z0),BB,zero=Z0)[6].primitive()[1]

from itertools import combinations
edges=list(combinations(range(4),2))
def connected(E):
 seen={0}
 while True:
  more=seen|{b for a,b in E if a in seen}|{a for a,b in E if b in seen}
  if more==seen:return len(seen)==4
  seen=more
UU=[P.Integer(1),T,P.Integer(1),P.Integer(1)]
Psi=pol(1)
rawpsi=P.expand(sum(P.prod(K[i,j]*UU[i]*UU[j] for i,j in E) for E in combinations(edges,3) if connected(E))/T)
Cpol=P.Poly(T*rawpsi,T,domain=P.QQ)
uz=P.Matrix(UU)
Bpol=P.Poly((uz.T*K[:4,:4]*uz)[0],T,domain=P.QQ)
kpol=P.Poly((uz.T*K[:4,4])[0],T,domain=P.QQ)
ap=P.Poly(A[0],T,domain=P.QQ);gp=P.Poly(B[0],T,domain=P.QQ)
assert ap.rem(P.Poly(rawpsi,T,domain=P.QQ)*kpol**2).is_zero
assert gp.rem(P.Poly(rawpsi,T,domain=P.QQ)*Bpol).is_zero
FN=P.Poly(T,T,domain=P.QQ)*P.Poly(P6,T,domain=P.QQ)
FD=P.Poly(rawpsi,T,domain=P.QQ)**19*kpol**15*Bpol**12
G=FN.gcd(FD);FN=FN.exquo(G);FD=FD.exquo(G)
assert (FN.degree(),FD.degree(),G.degree())==(49,53,24)
assert [(z.degree(),k,Cpol.rem(z).is_zero) for z,k in FD.factor_list()[1]]==[(1,9,False),(2,10,True),(2,12,False)]
assert Cpol.discriminant()>0

rr=-kpol.nth(0)/kpol.nth(1)
assert rr<0 and Cpol.eval(rr)!=0
div=P.Poly(T-rr,T,domain=P.QQ)
REG=FD.exquo(div**9)
def jet(Q,k=8):
 return [sum(F(int(z.p),int(z.q))*comb(i,j)*F(int(rr.p),int(rr.q))**(i-j) for i in range(j,Q.degree()+1) for z in [Q.nth(i)]) for j in range(k+1)]
def jm(A,B,k=8):
 return [sum(A[i]*B[j-i] for i in range(max(0,j-len(B)+1),min(j,len(A)-1)+1)) for j in range(k+1)]
def jb(A,p,k=8):
 L=[F(1)]+[F(0)]*k;D=L[:];x=[F(0)]+[a/A[0] for a in A[1:]]
 f=F(1)
 for j in range(1,k+1):
  L=jm(L,x,k);f*=(p-(j-1))/j
  D=[a+f*b for a,b in zip(D,L)]
 return D
reg=jet(REG);curve=jet(Cpol)
coef=jm(jm(jet(FN),jb(reg,-F(1))),jb(curve,-F(1,2)))[8]/reg[0]
assert type(coef) is F and coef!=0
print('pole coordinate',rr,'curve sign',P.sign(Cpol.eval(rr)),'resid rational sign',1 if coef>0 else -1,flush=True)
aa,dd=FN,FD
p=Cpol
factors=dd.factor_list()[1]
for q,k0 in factors:
 isbranch=p.rem(q).is_zero
 for k in range(k0,0 if isbranch else 1,-1):
  dd0=dd.exquo(q**k)
  if isbranch:
   pp=p.exquo(q);z=(P.Rational(1,2)-k)*pp*q.diff()
   b=(aa.rem(q)*dd0.invert(q)*z.invert(q)).rem(q)
   op=p*b.diff()+(p.diff()*P.Rational(1,2)-k*pp*q.diff())*b
  else:
   z=-(k-1)*p*q.diff()
   b=(aa.rem(q)*dd0.invert(q)*z.invert(q)).rem(q)
   op=q*(p*b.diff()+p.diff()*b*P.Rational(1,2))-(k-1)*p*q.diff()*b
  aa=(aa-dd0*op).exquo(q)
  dd=dd.exquo(q)
 print('reduced',q.degree(),isbranch,aa.degree(),dd.degree(),flush=True)
H,rem=aa.div(dd)
assert dd.degree()==3 and H.degree()==1 and H.nth(0)<0 and H.nth(1)<0
assert [(x.degree(),m) for x,m in dd.factor_list()[1]]==[(1,1),(2,1)] and dd.gcd(p).degree()==0
print('PASS exact elliptic Hermite reduction, nonzero infinity double pole after finite simple-pole reduction')
