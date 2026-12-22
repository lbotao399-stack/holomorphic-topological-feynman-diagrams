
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

from itertools import product
T=P.symbols('T')
def pol(c):return P.Poly(c,T,domain=P.ZZ)
Z0=pol(0);Z1=pol(1)
KDEN=lcm(*(u.denominator for row in D for u in row))
wstar=F(-4011009003,12040039010)
q=wstar.denominator
ray=(q,q*T,wstar.numerator,wstar.numerator)
ll=[pol(sum(int(D[i][j]*KDEN)*ray[j] for j in range(4))) for i in range(4)]
ww=[pol(x*KDEN) for x in ray]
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
def rawj(key):
 R=[Z0]*7
 for m in range(16):
  val=int(v[key][m]);poly=[pol(val)]
  for k in range(4):
   v0=[ll[k]+ww[k],-ww[k]] if m>>k&1 else [-ww[k],ww[k]]
   poly=jmul(poly,v0,zero=Z0)
  R=add(R,poly)
 return R
def bin_scaled(A,p):
 # Sum binomial*(A0)^6*(nonconstant/A0)^m.
 f=F(1);R=[Z0]*7;W=[Z1]+[Z0]*6;fac=2**6*factorial(6);E=[Z0]+A[1:]
 for j in range(7):
  c=f*fac;assert c.denominator==1
  R=add(R,scale(W,A[0]**(6-j)*int(c)))
  W=jmul(W,E,zero=Z0)
  f*= (p-j)/F(j+1)
 return R
def variations(Po,a,b):
 n=Po.degree()
 # Coefficients of (1+z)^n P((a+b z)/(1+z)).
 R=[0]*(n+1)
 for j in range(n+1):
  c=int(Po.nth(j))
  for k in range(j+1):
   f=c*comb(j,k)*a**(j-k)*b**k
   for i in range(n-j+1):R[i+k]+=f*comb(n-j,i)
 sig=[1 if f>0 else -1 for f in R if f]
 return sum(x!=y for x,y in zip(sig,sig[1:]))



n=24
rows=[at(i) for i in range(n+2)]
cf=[Z0]*7
basis=Z1
diff=rows[:n+1]
for i in range(n+1):
 for j in range(7):cf[j]+=basis*(diff[0][j]*(factorial(n)//factorial(i)))
 diff=[[b-a for a,b in zip(x,y)] for x,y in zip(diff,diff[1:])]
 basis*=pol(T-i)
assert [int(x.eval(n+1)) for x in cf]==[factorial(n)*x for x in rows[n+1]]
A=rawj('a'); DD=rawj('d'); assert DD[0].is_zero
B=DD[1:]+[Z0]
R=jmul(jmul(cf,bin_scaled(A,-F(3,2)),zero=Z0),bin_scaled(B,-F(7)),zero=Z0)[6]

wt=P.Rational(wstar.numerator,wstar.denominator)
ur=P.Matrix([1,T,wt,wt]);Dt=K[:4,:4];kvec=K[:4,4]
from itertools import combinations
edges=list(combinations(range(4),2))
def connected(E):
 seen={0}
 while True:
  more=seen|{b for a,b in E if a in seen}|{a for a,b in E if b in seen}
  if more==seen:return len(seen)==4
  seen=more
Psi=P.Poly(P.cancel(sum(P.prod(Dt[i,j]*ur[i]*ur[j] for i,j in E) for E in combinations(edges,3) if connected(E))/P.prod(ur)),T,domain=P.QQ)
L=P.Poly((ur.T*kvec)[0],T,domain=P.QQ)
Q=P.Poly((ur.T*Dt*ur)[0],T,domain=P.QQ)
c0=4017022008; M=q*KDEN
assert Psi.nth(0)==0 and Psi.nth(1)>0 and L.nth(0)>0 and Q.nth(0)>0
assert P.Poly(A[0],T,domain=P.QQ)==M**4*c0*Psi*L**2
assert P.Poly(B[0],T,domain=P.QQ)==M**4*c0*Psi*Q
def fq(x):return F(int(P.numer(x)),int(P.denom(x)))
def bcoeff(p,v):
 return binpoly([fq(p.nth(i)) for i in range(19)],v,18)
U0=bcoeff(Psi.exquo(P.Poly(T,T,domain=P.QQ)),-F(39,2))
U1=bcoeff(L,-F(15))
U2=bcoeff(Q,-F(12))
R18=conv(conv(conv([F(int(R.nth(i))) for i in range(19)],U0,18),U1,18),U2,18)[18]
fac=2**6*factorial(6)
R18=R18/(factorial(n)*fac**2*M**72)
print("normalized [T^18] sign", (R18>0)-(R18<0), "numerator digits",len(str(abs(R18.numerator))),"den digits",len(str(R18.denominator)))
print("normalized midpoint binary log exponent",R18.numerator.bit_length()-R18.denominator.bit_length())
print("rational sha",hashlib.sha256(str(R18).encode()).hexdigest())

assert R18<0
assert hashlib.sha256(str(R18).encode()).hexdigest()=="1cbec7fccf748bb33ee7a0e43ba59337da42c1e73b83e2d58d51293a8a09ac75"
A1=fq(Psi.nth(1)); L0=fq(L.nth(0));Q0=fq(Q.nth(0))
rational_pref=-720*10**28*wstar*R18/(c0**20*A1**19*L0**15*Q0**12)
assert rational_pref<0
sq=rational_pref**2/(c0*A1)
k=0
while sq>=10**(2*k+2): k+=1
while sq< F(10)**(2*k):k-=1
assert F(10)**(2*k)<sq<F(10)**(2*k+2)
print("actual signed coefficient in",(-10**(k+1),-10**k) if k>=0 else k)
print("F6(T,w*) min nonzero T degree",min(i for i in range(R.degree()+1) if R.nth(i)))

assert all(R.nth(i)==0 for i in range(18)) and R.nth(18)<0
assert ll[1].eval(0)==ww[1].eval(0)==0
assert F(10)**40<sq<F(10)**42
print("PASS joint-ideal vanishing generators and −10^21 < B*(w*) < −10^20")
