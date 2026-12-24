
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



def project(ray):
 global ll,ww
 ll=[pol(sum(int(D[i][j]*KDEN)*ray[j] for j in range(4))) for i in range(4)]
 ww=[pol(x*KDEN) for x in ray]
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
 assert R.degree()==72
 return R


pt=int(sys.argv[4]) if len(sys.argv)>4 else 1
R=project((1,pt*T,pt,pt))
u=P.Matrix([1,pt*T,pt,pt]);Dmat=K[:4,:4];kvec=K[:4,4]
from itertools import combinations
from math import isqrt
def tree(E):
 w={0}
 while True:
  v=w|{b for a,b in E if a in w}|{a for a,b in E if b in w}
  if v==w:return len(v)==4
  w=v
edges=list(combinations(range(4),2))
Psi=P.Poly(P.cancel(sum(P.prod(Dmat[i,j]*u[i]*u[j] for i,j in E) for E in combinations(edges,3) if tree(E))/P.prod(u)),T,domain=P.QQ)
L=P.Poly((u.T*kvec)[0],T,domain=P.QQ)
Q=P.Poly((u.T*Dmat*u)[0],T,domain=P.QQ)
def fq(x):return F(int(P.numer(x)),int(P.denom(x)))
def compact_b(poly):
 n=poly.degree()
 B=[fq(poly.nth(k))/comb(n,k) for k in range(n+1)]
 d=lcm(*(x.denominator for x in B));return [int(x*d) for x in B],d
P0,d0=compact_b(R)
SCALE=max(map(abs,P0))
init=[(P0,SCALE)]+[compact_b(a) for a in (Psi,L,Q)]
assert all(min(p)>0 for p,d in init[1:])
def split(pd):
 A,d=pd;n=len(A)-1
 B,C=[],[]
 for k in range(n+1):
  B.append(A[0]<<(n-k));C.append(A[-1]<<(n-k));A=[x+y for x,y in zip(A,A[1:])]
 return (B,d<<n),(C[::-1],d<<n)
def root(X):
 # dyadic enclosure, using exact floor square root
 k=1<<100
 n=isqrt(X.numerator*k*k//X.denominator)
 return F(n,k),F(n+1,k)
denomQ=1<<2048
def range_poly(pd):
 p,d=pd;return F(min(p),d),F(max(p),d)
def integrate(N):
 total_lo=total_hi=0
 def visit(pd,a,b,depth):
  nonlocal total_lo,total_hi
  if depth:
   data=list(map(split,pd));m=(a+b)/2
   visit([x[0] for x in data],a,m,depth-1)
   visit([x[1] for x in data],m,b,depth-1)
  else:
   nl,nh=range_poly(pd[0]); (al,ah),(ll,lh),(ql,qh)=map(range_poly,pd[1:])
   dl=al**19*ll**15*ql**12*root(al)[0]
   dh=ah**19*lh**15*qh**12*root(ah)[1]
   wl=root(a*(1-b)**7)[0];wh=root(b*(1-a)**7)[1]
   assert dl>0
   k0,k1=wl/dh,wh/dl
   lo=min(nl*k0,nl*k1)*(b-a)*denomQ
   hi=max(nh*k0,nh*k1)*(b-a)*denomQ
   total_lo+=lo.numerator//lo.denominator
   total_hi+=-((-hi.numerator)//hi.denominator)
 visit(init,F(0),F(1),N)
 return total_lo,total_hi
for d in (5,7,9):
 lo,hi=integrate(d)
 print("lower upper signs and bit sizes",d,(lo>0)-(lo<0),(hi>0)-(hi<0),abs(lo).bit_length(),abs(hi).bit_length(),flush=True)
 if lo>0 or hi<0: break
assert lo>0 or hi<0
print('point',pt,'physical sign',-1 if lo>0 else 1)

assert d==5 and pt in (1,100,1000)
if pt==1: assert lo>=1<<1847 and 0<lo<=hi<1<<1860
if pt==100: assert lo>=1<<1377 and 0<lo<=hi<1<<1385
if pt==1000: assert -(1<<1130)<lo<=hi<=-(1<<1119)
print("PASS certified pointwise endpoint integral enclosure")
