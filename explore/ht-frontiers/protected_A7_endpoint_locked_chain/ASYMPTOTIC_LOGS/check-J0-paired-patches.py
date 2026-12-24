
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

def parse_u(xs):
 u=list(map(F,xs))
 assert len(u)==4 and min(u)>=0 and sum(u)>0
 return [x/sum(u) for x in u]
def rational(z):
 return F(int(z.p),int(z.q))
def eval_u(u,bits=128):
 pp=[x/sum(z*y for z,y in zip(row,u)) for x,row in zip(u,D)]
 q=sum(pp);s=[p/q for p in pp]
 AA=shift(ad('a',s),-q,6);DD=shift(ad('d',s),-q,7)
 assert AA[0]>0 and DD[0]==0 and DD[1]>0
 R=conv(shift(rawnum(s),-q,6),binpoly(AA,-F(3,2)),6)
 Z=conv(R,binpoly(DD[1:],-F(7)),6)[6]
 t=[sum(z*y for z,y in zip(row,u)) for row in D]
 c0=4017022008;tau=DD[1]*q/c0
 J=tau/(q**4*prod(t))
 k=[rational(K[i,4]) for i in range(4)]
 assert AA[0]==c0*tau*sum(a*b for a,b in zip(k,u))**2/sum(a*b for a,b in zip(t,u))
 # F_real(u) = factor * sqrt(radicand) for normalized angular density in du1 du2 du3.
 factor=-720*10**28*Z*J/(AA[0]*DD[1]**7)
 rad=prod(s)/AA[0]
 b=1<<bits
 root_floor=isqrt((rad.numerator*b*b)//rad.denominator)
 lo,hi=F(root_floor,b),F(root_floor+1,b)
 if lo*lo==rad:hi=lo
 val=sorted((factor*lo,factor*hi))
 return dict(u=list(map(str,u)),s=list(map(str,s)),r=str(-q),radial_sign=(-1 if Z>0 else 1 if Z<0 else 0),
             jacobian=str(J),factor=str(factor),radicand=str(rad),lower=str(val[0]),upper=str(val[1]))

SCL=1<<192
class Box:
 __slots__=('l','h')
 def __init__(self,x=0,y=None,raw=False):
  if raw:self.l=x;self.h=y;return
  x=F(x);y=x if y is None else F(y)
  self.l=x.numerator*SCL//x.denominator
  self.h=-((-y.numerator*SCL)//y.denominator)
 def __add__(self,b):
  if not isinstance(b,Box):b=Box(b)
  return Box(self.l+b.l,self.h+b.h,True)
 __radd__=__add__
 def __neg__(self):return Box(-self.h,-self.l,True)
 def __sub__(self,b):return self+(-b if isinstance(b,Box) else -Box(b))
 def __rsub__(self,b):return -self+b
 def __mul__(self,b):
  if not isinstance(b,Box):b=Box(b)
  t=[self.l*b.l,self.l*b.h,self.h*b.l,self.h*b.h]
  return Box(min(t)//SCL,-((-max(t))//SCL),True)
 __rmul__=__mul__
 def __truediv__(self,b):
  if not isinstance(b,Box):b=Box(b)
  assert b.l>0 or b.h<0
  vals=[(a*SCL,d) if d>0 else (-a*SCL,-d) for a in (self.l,self.h) for d in (b.l,b.h)]
  return Box(min(n//d for n,d in vals),max(-((-n)//d) for n,d in vals),True)
 def sqrt(self):
  assert self.l>=0
  return Box(isqrt(self.l*SCL),isqrt(self.h*SCL)+1,True)
 def ends(self):return F(self.l,SCL),F(self.h,SCL)
def jc(a,b,n=6):
 z=[Box() for _ in range(n+1)]
 for i,c in enumerate(a):
  for j,d in enumerate(b[:n+1-i]):
   z[i+j]+=c*d
 return z
def powj(l,n):
 R=[Box(1)]
 for _ in range(n):R=jc(R,l)
 return R
def normj(a,p):
 assert a[0].l>0
 z=[Box()]+[x/a[0] for x in a[1:]]
 W=[Box(1)];R=[Box(1)]+[Box() for _ in range(6)];f=F(1)
 for k in range(1,7):
  W=jc(W,z);f*=(p-(k-1))/k
  R=[x+f*y for x,y in zip(R,W)]
 return R

def shifted_compact(center):
 p=[x/sum(z*y for z,y in zip(row,center)) for x,row in zip(center,D)]
 y0=[-z for z in p]
 W=list(U[0]);den=1
 for axis,aa in enumerate(y0):
  n,d=aa.numerator,aa.denominator;den*=d**6
  matrix=[]
  for power in range(7):
   vv=[0]*7
   for i in range(7-power):
    for j in range(power+1):
     vv[i+j]+=comb(6-power,i)*comb(power,j)*n**(6-power-i)*(d-n)**(power-j)*d**i*(-d)**j
   matrix.append(vv)
  stride=7**(3-axis)
  V=[0]*2401
  for b in range(0,2401,7*stride):
   for off in range(stride):
    for k in range(7):
     V[b+off+k*stride]=sum(W[b+off+j*stride]*matrix[j][k] for j in range(7))
  W=V
 return y0,W,den
def ibox(center,eps):
 u=[Box(x-eps,x+eps) for x in center[:3]]
 u.append(1-sum(u))
 assert min(z.l for z in u)>0
 t=[sum(z*x for z,x in zip(vv,u)) for vv in D]
 pp=[x/y for x,y in zip(u,t)];q=sum(pp);s=[p/q for p in pp]
 y=[[-p,z] for p,z in zip(pp,s)]
 A=[];Dd=[]
 for key,R in [('a',A),('d',Dd)]:
  R.extend(Box() for _ in range(8))
  for j in range(16):
   z=sum((-1)**(j^k).bit_count()*int(v[key][15-k]) for k in range(16) if k&~j==0)
   W=[Box(z)]
   for i in range(4):
    if j>>i&1:W=jc(W,y[i],7)
   for i,w in enumerate(W):R[i]+=w

 y0,coeffs,den=shifted_compact(center)
 Y=[[powj([yy[0]-p0,yy[1]],i) for i in range(7)] for yy,p0 in zip(y,y0)]
 N=[Box() for _ in range(7)]
 for j,z in enumerate(coeffs):
  if not z: continue
  e=inds(j,7)
  W=[Box(F(z,den))]
  for i,k in enumerate(e):W=jc(W,Y[i][k])
  N=[a+b for a,b in zip(N,W)]
 N=jc(N,powj([-q,Box(1)],5))
 AA=A[:7];Ls=Dd[1:8]
 Q=[[(1 if i==j else 0)-pp[i]*D[i][j] for j in range(4)] for i in range(4)]
 def det3(M):
  a,b,c=M
  return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
 tau=sum(det3([[Q[i][j] for j in range(4) if j!=k] for i in range(4) if i!=k]) for k in range(4))
 kval=[rational(K[i,4]) for i in range(4)]
 ku=sum(x*y for x,y in zip(kval,u));ut=sum(x*y for x,y in zip(u,t))
 AA[0]=4017022008*tau*ku*ku/ut
 Ls[0]=4017022008*tau/q
 assert AA[0].l>0 and Ls[0].l>0 and Dd[0].l<=0<=Dd[0].h
 Z=jc(jc(N,normj(AA,-F(3,2))),normj(Ls,-F(7)))[6]
 q2=q*q;q4=q2*q2
 Jac=tau/(q4*prod(t))
 rad=(prod(s)/AA[0]).sqrt()
 a0=AA[0];d0=Ls[0];d2=d0*d0;d7=d2*d2*d2*d0
 val=(-720*10**28)*Z*Jac*rad/(a0*d7)
 return val.ends()





e=F(1,10**6)
a,b=ibox(parse_u((1,1000,1,1)),e)
c,d=ibox(parse_u((1,1,1000,1)),e)
assert a>0 and d<0 and b+d<-7*10**13
assert (b+d)*(2*e)**3<-F(57,10**5)
print('PASS permutation-paired positive box and negative image have strict negative union')
