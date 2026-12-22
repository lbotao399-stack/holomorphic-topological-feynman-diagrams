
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
T,W=P.symbols('T W')
def pol(c):return P.Poly(c,T,W,domain=P.ZZ)
Z0=pol(0);Z1=pol(1)
KDEN=lcm(*(u.denominator for row in D for u in row))
ray=(1,T,W,1)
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
def at(k,jj):
 l=[int(x.eval({T:k,W:jj})) for x in ll];w=[int(x.eval({T:k,W:jj})) for x in ww]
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



# t-linear signed jet acquisition (dual arithmetic before W interpolation).
class Dual:
 def __init__(self,x=0,y=0):self.x=x;self.y=y
 def __add__(self,q):
  if not isinstance(q,Dual):q=Dual(q)
  return Dual(self.x+q.x,self.y+q.y)
 __radd__=__add__
 def __neg__(self):return Dual(-self.x,-self.y)
 def __sub__(self,q):return self+-q
 def __mul__(self,q):
  if not isinstance(q,Dual):q=Dual(q)
  return Dual(self.x*q.x,self.y*q.x+self.x*q.y)
 __rmul__=__mul__
def atdual(k,base):
 l=[Dual(int(x.eval({T:k,W:base})),int(x.diff(W).eval({T:k,W:base}))) for x in ll]
 w=[Dual(int(x.eval({T:k,W:base})),int(x.diff(W).eval({T:k,W:base}))) for x in ww]
 bs=[[jmul(jp([-w[i],w[i]],6-e),jp([l[i]+w[i],-w[i]],e)) for e in range(7)] for i in range(4)]
 R=[0]*7
 for j,c in enumerate(U[0]):
  if c:
   e=inds(j,7);t=[c]
   for i,k in enumerate(e):t=jmul(t,bs[i][k])
   R=add(R,t)
 return jmul(R,jp([-1,1],5))
def interp_exact(vals):
 n=len(vals)-1
 p=Z0;f=Z1
 for i in range(n+1):
  p+=f*vals[0]*(factorial(n)//factorial(i))
  vals=[b-a for a,b in zip(vals,vals[1:])]
  f*=pol(T-i)
 return p
def cap(p):
 return P.Poly.from_dict({e:z for e,z in p.terms() if e[1]<2},(T,W),domain=P.ZZ)
def jcap(A,B):
 R=[Z0]*7
 for i,a in enumerate(A):
  for j,b in enumerate(B[:7-i]):R[i+j]+=cap(a*b)
 return R
def bin_cap(A,p):
 f=F(1);R=[Z0]*7;L=[Z1]+[Z0]*6;fac=2**6*factorial(6);E=[Z0]+A[1:]
 for j in range(7):
  m=f*fac;assert m.denominator==1
  R=add(R,[cap(z*A[0]**(6-j))*int(m) for z in L])
  L=jcap(L,E)
  f*= (p-j)/F(j+1)
 return R
def finish(N,A,D0):
 assert D0[0].is_zero
 B=D0[1:]+[Z0]
 return jcap(jcap(N,bin_cap(A,-F(3,2))),bin_cap(B,-F(7)))[6].primitive()[1]
def bern_sign(coeff,a,b):
 a,b=F(a),F(b)
 n=len(coeff)-1
 G=lcm(a.denominator,b.denominator)
 A=int(a*G);D=int((b-a)*G)
 C=[D**j*sum(coeff[i]*comb(i,j)*A**(i-j)*G**(n-i) for i in range(j,n+1)) for j in range(n+1)]
 L=lcm(*(comb(n,j) for j in range(n+1)))
 C=[z*(L//comb(n,j)) for j,z in enumerate(C)]
 bb=[sum(C[j]*comb(k,j) for j in range(k+1)) for k in range(n+1)]
 return 1 if min(bb)>0 else -1 if max(bb)<0 else 0

A0=rawj('a');D00=rawj('d')
def inter_w(P0,base):
 out={}
 for (i,j),z in P0.terms():
  out[i,0]=out.get((i,0),0)+z*base**j
  if j:out[i,1]=out.get((i,1),0)+z*j*base**(j-1)
 return P.Poly.from_dict(out,(T,W),domain=P.ZZ)
def vals(base):
 dd=[atdual(k,base) for k in range(26)]
 N=[interp_exact([dd[i][j].x for i in range(25)])+pol(W)*interp_exact([dd[i][j].y for i in range(25)]) for j in range(7)]
 for j in range(7):
  assert N[j].eval({T:25,W:0})==factorial(24)*dd[25][j].x
  assert N[j].diff(W).eval({T:25,W:0})==factorial(24)*dd[25][j].y
 R=finish(N,[inter_w(q,base) for q in A0],[inter_w(q,base) for q in D00])
 return R.eval(W,0),R.diff(W).eval(W,0)
for w0 in (128,256):
 P0,P1=vals(w0)
 a,b=F(0),F(10000)
 assert P0.eval(a)>0>P0.eval(b)
 for _ in range(27):
  m=(a+b)/2
  if P0.eval(m)>0:a=m
  else:b=m
 sg=bern_sign([int(P1.nth(i)) for i in range(P1.degree()+1)],a,b)
 assert sg==(1 if w0==128 else -1)
 print(w0,str(a),str(b),sg,flush=True)
print('PASS horizontal turn localized in (128,256)')
