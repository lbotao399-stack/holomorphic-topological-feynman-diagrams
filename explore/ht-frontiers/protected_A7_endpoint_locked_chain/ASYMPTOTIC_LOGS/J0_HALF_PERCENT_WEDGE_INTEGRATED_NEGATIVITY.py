import resource,time
begin_monotonic=time.monotonic()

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
T,E=P.symbols('T E')
def pol(c):return P.Poly(c,T,E,domain=P.ZZ)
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




d=P.symbols('d')
u=P.Matrix([E,T,1,1+d]);Dmat=K[:4,:4];kvec=K[:4,4]
from itertools import combinations
def tree(E1):
 S={0}
 while True:
  W=S|{b for a,b in E1 if a in S}|{a for a,b in E1 if b in S}
  if W==S:return len(W)==4
  S=W
edges=list(combinations(range(4),2))
trees=[S for S in combinations(edges,3) if tree(S)]
def Qp(expr):return P.Poly(expr,T,E,d,domain=P.QQ)
Psi=Qp(sum(P.prod(Dmat[i,j] for i,j in S)*P.prod(u[h]**(sum(h in edge for edge in S)-1) for h in range(4)) for S in trees))
Lin=Qp((u.T*kvec)[0]);Qua=Qp((u.T*Dmat*u)[0])
assert [p.total_degree() for p in (Psi,Lin,Qua)]==[2,1,2]
def fq(x):return F(int(P.numer(x)),int(P.denom(x)))
def norm(poly):return sum(fq(abs(x)) for x in poly.coeffs())
rawGeom=list(map(norm,(Psi,Lin,Qua)))
geom=[norm(p.clear_denoms(convert=True)[1]) for p in (Psi,Lin,Qua)]
lv=[norm(Qp(KDEN*x)) for x in Dmat*u];wv=[norm(Qp(KDEN*x)) for x in u]
g=[a+2*b for a,b in zip(lv,wv)]
h=[2*b for b in wv]
def determinant_majorant(key):
 return sum(abs(int(v[key][m]))*prod(g[i] if m>>i&1 else h[i] for i in range(4)) for m in range(16))
def bin_majorant(alpha):
 fac=2**6*factorial(6)
 out=F(0);a=F(1)
 for j in range(7):
  out+=abs(fac*a)
  a*= (alpha-j)/F(j+1)
 assert out.denominator==1
 return out
RA=determinant_majorant('a');RB=determinant_majorant('d')
M=(factorial(24)*32*sum(map(abs,U[0]))*prod(a**6 for a in g)
   *bin_majorant(-F(3,2))*RA**6*bin_majorant(-F(7))*RB**6)
assert M>0
Nmaj=F(2*72+39*2+30+24*2)*M*prod(geom)
# Taylor margin comes from the actual verified midpoint guards on epsilon∈[1/1000,1/700].
margin=F(1,14000**76)
# On compact t, u_1=t, u_2=1−t; use their two positive star terms and diagonals.
def star(i):return fq(prod(Dmat[i,j] for j in range(4) if j!=i))
pm=min(star(1),star(2))/2
lm=min(fq(kvec[1]),fq(kvec[2]))
qm=min(fq(Dmat[1,1]),fq(Dmat[2,2]))/2
assert min(pm,lm,qm)>0
inv=1/(pm**19*min(pm,F(1))*lm**15*qm**12)
shapeLip=M*inv*(72+39*rawGeom[0]/pm+15*rawGeom[1]/lm+24*rawGeom[2]/qm)
endpoint=F(1,1<<984)

KJET=36
sumabs=sum(map(abs,U[0]))
# Raw dual evaluations pack coefficients of d=q−1 to order 2 in a balanced power-of-two base.
def raw_dual(a,b,cap):
 y=[b,a,1,1]; vv=[z*KDEN for z in y]; dd=[0,0,0,KDEN]
 lt=[sum(int(D[i][j]*KDEN)*y[j] for j in range(4)) for i in range(4)]
 ld=[int(D[i][3]*KDEN) for i in range(4)]
 bound=32*sumabs*prod((abs(lt[i])+abs(ld[i])+2*(abs(vv[i])+abs(dd[i])))**6 for i in range(4))
 base=1<<(bound.bit_length()+2); modulus=base**(cap+1)
 ww=[a+base*b for a,b in zip(vv,dd)];ll=[a+base*b for a,b in zip(lt,ld)]
 def mul(a,b):
  return [sum(a[j]*b[i-j] for j in range(max(0,i-len(b)+1),min(i,len(a)-1)+1))%modulus for i in range(7)]
 def power(a,n):
  r=[1]
  for _ in range(n):r=mul(r,a)
  return r
 bs=[[mul(power([-ww[i],ww[i]],6-k),power([ll[i]+ww[i],-ww[i]],k)) for k in range(7)] for i in range(4)]
 N=[[sum(U[0][k+j]*bs[3][j][i] for j in range(7))%modulus for i in range(7)] for k in range(0,2401,7)]
 for ax in (2,1,0):
  C1=[]
  for i in range(0,len(N),7):
   C1.append([sum(N[i+j][h]*bs[ax][j][k-h] for j in range(7) for h in range(k+1))%modulus for k in range(7)])
  N=C1
 assert len(N)==1
 out=mul(N[0],power([-1,1],5))
 def unpack(r):
  A=[]
  for j in range(cap+1):
   v=r%base
   if v>=base//2:v-=base
   assert abs(v)<=bound
   A.append(v)
   r=(r-v)//base
  return A+[0]*(KJET-cap)
 return list(map(unpack,out))

import ctypes as ct
import ctypes.util
class MPZ(ct.Structure):
 _fields_=[('alloc',ct.c_int),('size',ct.c_int),('limbs',ct.POINTER(ct.c_ulong))]
PPP=ct.POINTER(MPZ)
lib=ct.CDLL(ctypes.util.find_library('gmp'))
zinit=lib.__gmpz_init;zinit.argtypes=[PPP];zinit.restype=None
zclear=lib.__gmpz_clear;zclear.argtypes=[PPP];zclear.restype=None
zset=lib.__gmpz_set_str;zset.argtypes=[PPP,ct.c_char_p,ct.c_int];zset.restype=ct.c_int
zmul=lib.__gmpz_mul;zmul.argtypes=[PPP,PPP,PPP];zmul.restype=None
zget=lib.__gmpz_get_str;zget.argtypes=[ct.c_char_p,ct.c_int,PPP];zget.restype=ct.c_char_p
def bigintmul(x,y):
 if min(x.bit_length(),y.bit_length())<20000:return x*y
 P1,Q1,R1=MPZ(),MPZ(),MPZ()
 for a in (P1,Q1,R1):zinit(ct.byref(a))
 try:
  assert zset(ct.byref(P1),format(x,'x').encode(),16)==0
  assert zset(ct.byref(Q1),format(y,'x').encode(),16)==0
  zmul(ct.byref(R1),ct.byref(P1),ct.byref(Q1))
  b=ct.create_string_buffer((x.bit_length()+y.bit_length()+3)//4+4)
  return int(zget(b,16,ct.byref(R1)),16)
 finally:
  for a in (P1,Q1,R1):zclear(ct.byref(a))
assert bigintmul((1<<25000)-123,-((1<<24000)+456))==((1<<25000)-123)*(-((1<<24000)+456))


def raw_dual_packed(a,b,cap):
 y=[b,a,1,1]; vv=[z*KDEN for z in y]; dd=[0,0,0,KDEN]
 lt=[sum(int(D[i][j]*KDEN)*y[j] for j in range(4)) for i in range(4)]
 ld=[int(D[i][3]*KDEN) for i in range(4)]
 bound=32*sumabs*prod((abs(lt[i])+abs(ld[i])+2*(abs(vv[i])+abs(dd[i])))**6 for i in range(4))
 bits=bound.bit_length()+2;base=1<<bits
 stride=25;z=1<<(bits*stride);mask=(1<<(7*bits*stride))-1
 # q degree <=24 throughout the four-coordinate contraction, so q occupies the complete 25-digit lower stride.
 def mul(a,b):return bigintmul(a,b)&mask
 def power(a,n):
  r=1;a&=mask
  for _ in range(n):r=mul(r,a)
  return r
 w=[a+base*b for a,b in zip(vv,dd)];l=[a+base*b for a,b in zip(lt,ld)]
 f0=[x*(z-1) for x in w];f1=[a+b*(1-z) for a,b in zip(l,w)]
 B=[]
 for i in range(4):
  x=[power(f0[i],j) for j in range(7)];y0=[power(f1[i],j) for j in range(7)]
  B.append([mul(x[6-k],y0[k]) for k in range(7)])
 C1=[sum(int(U[0][j+k])*B[3][k] for k in range(7))&mask for j in range(0,2401,7)]
 for ax in (2,1,0):
  C1=[sum(mul(C1[i+j],B[ax][j]) for j in range(7))&mask for i in range(0,len(C1),7)]
 assert len(C1)==1
 out=mul(C1[0],power(z-1,5))
 R=[[] for _ in range(7)]
 for k in range(7*stride):
  v=out&(base-1)
  if v>=base//2:v-=base
  assert abs(v)<=bound
  j,h=divmod(k,stride)
  if h<=cap:R[j].append(v)
  out=(out-v)>>bits
 assert all(len(a)==cap+1 for a in R)
 return [a+[0]*(KJET-cap) for a in R]

def raw_node(i,j,cap):
 return raw_dual_packed(i,j,cap) if cap>=12 else raw_dual(i,j,cap)
n=24;fn=factorial(n)
rows={}
for i in range(n+1):
 for j in range(n-i+1):
  rows[i,j]=raw_node(i,j,min(KJET,n-i-j))
  if len(rows)%40==0:print('adaptive raw jet nodes checked',len(rows),flush=True)
print('325 exact transverse raw jets',flush=True)
bx=[Z1];by=[Z1]
for i in range(n):bx.append(bx[-1]*pol(T-i));by.append(by[-1]*pol(E-i))

# Exact triangular mixed Newton forward differences, then separable Horner in falling factorials.
def difference_table(xs):
 ys=[]
 while xs:
  ys.append(xs[0])
  xs=[[b-a for a,b in zip(x,y)] for x,y in zip(xs,xs[1:])]
 return ys
dx={}
for j in range(n+1):
 r=difference_table([[x for v0 in rows[i,j] for x in v0] for i in range(n-j+1)])
 for i,z0 in enumerate(r):dx[i,j]=z0
dxy={}
for i in range(n+1):
 r=difference_table([dx[i,j] for j in range(n-i+1)])
 for j,z0 in enumerate(r):
  div0=factorial(i)*factorial(j);assert fn%div0==0
  dxy[i,j]=[v0*(fn//div0) if k%(KJET+1)<=n-i-j else 0 for k,v0 in enumerate(z0)]
out=[]
def addlist(A,B):
 R=[0]*max(len(A),len(B))
 for i,x in enumerate(A):R[i]+=x
 for i,x in enumerate(B):R[i]+=x
 return R
for k in range(7*(KJET+1)):
 cy=[]
 for j in range(n+1):
  A=[]
  for i in range(n-j,-1,-1):
   A=addlist([dxy[i,j][k]],addlist([0]+A,[-i*a for a in A]))
  cy.append(A)
 ans=[]
 for j in range(n,-1,-1):
  cur=[[] for _ in range(len(ans)+1)]
  cur[0]=cy[j][:]
  for i,a in enumerate(ans):
   cur[i]=addlist(cur[i],[-j*x for x in a])
   cur[i+1]=addlist(cur[i+1],a)
  ans=cur
 out.append(P.Poly.from_dict({(i,j):x for j,a in enumerate(ans) for i,x in enumerate(a) if x},(T,E),domain=P.ZZ))
cf=[out[i:i+KJET+1] for i in range(0,len(out),KJET+1)]
for i,j in ((25,0),(1,24),(7,19),(0,25)):
 target=raw_node(i,j,min(n,KJET))
 assert [[int(f.eval({T:i,E:j})) for f in r] for r in cf]==[[fn*x for x in r] for r in target]
print('three transverse channels and four off-grid checks complete',flush=True)
# Exact signed Kronecker multiplication in the two retained polynomial axes.

def pmul(A,B):
 if A.is_zero or B.is_zero:return Z0
 a=A.as_dict();b=B.as_dict()
 if min(len(a),len(b))<10:return A*B
 m=A.degree(T)+B.degree(T)+1
 blocks=(A.degree(E)+B.degree(E))*m+m
 maxa=max(abs(int(x)) for x in a.values());maxb=max(abs(int(x)) for x in b.values())
 width=(maxa.bit_length()+maxb.bit_length()+min(len(a),len(b)).bit_length()+9)//8
 base=1<<(8*width)
 def encode(r):
  p=bytearray(blocks*width);q=bytearray(blocks*width)
  for (i,j),c in r.items():
   c=int(c);dest=p if c>0 else q
   k=(i+m*j)*width
   dest[k:k+width]=abs(c).to_bytes(width,'little')
  return int.from_bytes(p,'little')-int.from_bytes(q,'little')
 s=bigintmul(encode(a),encode(b)).to_bytes(blocks*width,'little',signed=True)
 out={};carry=0
 for k in range(blocks):
  v=int.from_bytes(s[k*width:(k+1)*width],'little')+carry
  carry=int(v>=base//2)
  if carry:v-=base
  if v:out[k%m,k//m]=v
 return P.Poly.from_dict(out,(T,E),domain=P.ZZ)
for a,b in zip(cf[2],cf[5]):
 # a lightweight sparse independent pmul check
 l=pol(1+T+2*E+T*E)
 assert pmul(a,l)==a*l

# Exact 3-axis signed Kronecker multiplication, retaining the requested delta prefix.
def muljet(A,B):
 aa={(i,j,k):int(v0) for k,p in enumerate(A) for (i,j),v0 in p.as_dict().items() if v0}
 bb={(i,j,k):int(v0) for k,p in enumerate(B) for (i,j),v0 in p.as_dict().items() if v0}
 if not aa or not bb:return [Z0]*(KJET+1)
 da=[max(k[j] for k in aa) for j in range(3)]
 db=[max(k[j] for k in bb) for j in range(3)]
 nx=da[0]+db[0]+1;ny=da[1]+db[1]+1;ts=nx*ny
 nz=min(KJET,da[2]+db[2])+1
 maxa=max(abs(v0) for v0 in aa.values());maxb=max(abs(v0) for v0 in bb.values())
 width=(maxa.bit_length()+maxb.bit_length()+min(len(aa),len(bb)).bit_length()+9)//8
 base=1<<(8*width)
 def pack(A,degree):
  p=bytearray((degree+1)*ts*width);q=bytearray((degree+1)*ts*width)
  for (i,j,k),c in A.items():
   v0=(i+nx*j+ts*k)*width;dest=p if c>0 else q
   dest[v0:v0+width]=abs(c).to_bytes(width,'little')
  return int.from_bytes(p,'little')-int.from_bytes(q,'little')
 prod0=bigintmul(pack(aa,da[2]),pack(bb,db[2]))
 count=nz*ts
 raw=(prod0&((1<<(8*width*count))-1)).to_bytes(count*width,'little')
 # Every true retained coefficient has absolute value < base/2; balanced decoding uniquely recovers it.
 C=[{} for _ in range(KJET+1)];carry=0
 for k in range(count):
  v0=int.from_bytes(raw[k*width:(k+1)*width],'little')+carry
  carry=int(v0>=base//2)
  if carry:v0-=base
  if v0:C[k//ts][k%nx,(k%ts)//nx]=v0
 return [P.Poly.from_dict(a,(T,E),domain=P.ZZ) for a in C]
class V:
 def __init__(self,ls):
  if isinstance(ls,V):self.a=ls.a
  elif isinstance(ls,(list,tuple)):self.a=list(ls)+[Z0]*(KJET+1-len(ls))
  else:self.a=[ls if isinstance(ls,P.Poly) else pol(ls)]+[Z0]*KJET
 def __add__(a,b):
  b=V(b)
  return V([x+y for x,y in zip(a.a,b.a)])
 __radd__=__add__
 def __neg__(a):return V([-x for x in a.a])
 def __sub__(a,b):return a+(-V(b))
 def __mul__(a,b):
  if isinstance(b,int):return V([x*b for x in a.a])
  if isinstance(b,P.Poly) and b.total_degree()<=1:return V([x*b for x in a.a])
  b=V(b);return V(muljet(a.a,b.a))
 __rmul__=__mul__
 def __pow__(a,n):
  r=V(1)
  while n:
   if n&1:r=r*a
   n//=2
   if n:a=a*a
  return r
 def de(a):return V([x.diff(E) for x in a.a])
 def is_zero(a):return all(p.is_zero for p in a.a)
Z=V(0);O=V(1)
def zconv(a,b):return jmul(a,b,zero=Z)
def fromtri(p):
 p=P.Poly(p,T,E,d,domain=P.ZZ)
 R=[{} for _ in range(KJET+1)]
 for (i,j,k),v0 in p.as_dict().items():
  if k<=KJET:R[k][i,j]=v0
 return V([P.Poly.from_dict(rr,(T,E),domain=P.ZZ) for rr in R])
lv0=[fromtri(KDEN*x) for x in Dmat*u];wv0=[fromtri(KDEN*x) for x in u]
def detjet(key):
 out=[Z]*7
 for m in range(16):
  p=[V(int(v[key][m]))]
  for k in range(4):
   x=[lv0[k]+wv0[k],-wv0[k]] if m>>k&1 else [-wv0[k],wv0[k]]
   p=zconv(p,x)
  out=add(out,p)
 return out
AJ=detjet('a');DJ=detjet('d')
assert DJ[0].is_zero();BJ=DJ[1:]+[Z]

print('exact transverse determinant jets ready',flush=True)
def padded(A,p):
 # D_n = (2^n n!) A0^n [z^n](A/A0)^p.
 powers=[O]
 for _ in range(6):powers.append(powers[-1]*A[0])
 EA=[Z]+[A[j]*powers[j-1] for j in range(1,7)]
 Dn=[O]
 for n in range(1,7):
  c=Z
  for j in range(1,n+1):
   k=2**j*(factorial(n-1)//factorial(n-j))*((p+1)*j-n)
   assert k.denominator==1
   if k:c=c+(EA[j]*Dn[n-j])*int(k)
  Dn.append(c)
 return [(powers[6-n]*Dn[n])*(2**(6-n)*(factorial(6)//factorial(n))) for n in range(7)]
A7=padded(AJ,-F(3,2));print('first exact padded jet',flush=True)
B7=padded(BJ,-F(7));print('second exact padded jet',flush=True)
tmp=zconv(list(map(V,cf)),A7); print('first exact signed contraction',flush=True)
R=sum((tmp[j]*B7[6-j] for j in range(7)),Z)
print('second exact signed contraction',flush=True)
PV,LV,QV=[fromtri(x.clear_denoms(convert=True)[1].as_expr()) for x in (Psi,Lin,Qua)]

print('exact degree-36 transverse numerator jets ready for lower complement',flush=True)
from math import isqrt
delta=F(1,200)
def pY(x):return P.Poly(x,T,domain=P.QQ)
def qq(x):return P.Rational(x.numerator,x.denominator)
z0=pY(0)
def shape_tail(small,rho,low,high):
 # Uniform actual chart coordinates, weighted in d; bound each y coefficient separately.
 ur=P.Matrix([qq(1-low),T,qq(high),qq(high)*(1+qq(rho))]) if small else P.Matrix([qq(high),T,1,1+qq(rho)])
 wB=[pY(KDEN*x) for x in ur];lB=[pY(KDEN*x) for x in Dmat*ur]
 w0=[2*x for x in wB];w1=[l+2*w for l,w in zip(lB,wB)]
 BP=[[a**(6-k)*b**k for k in range(7)] for a,b in zip(w0,w1)]
 aug=[pY(abs(c)) for c in U[0]]
 for j in range(3,-1,-1):
  aug=[sum((aug[i+k]*BP[j][k] for k in range(7)),z0) for i in range(0,len(aug),7)]
 def detB(key):
  return sum((abs(int(v[key][m]))*prod(w1[i] if m>>i&1 else w0[i] for i in range(4)) for m in range(16)),z0)
 RM=aug[0]*(factorial(24)*32*qq(bin_majorant(-F(3,2))*bin_majorant(-F(7))))*detB('a')**6*detB('d')**6
 return [fq(RM.nth(i))*(delta/rho)**(KJET+1) for i in range(73)]
def homog(V0,n):
 out=[]
 for p in V0.a:
  r={}
  for (i,j),a in p.as_dict().items():
   assert n>=i+j
   for h in range(j+1):
    k=(i,n-i-j+h)
    r[k]=r.get(k,0)+int(a)*comb(j,h)*(-1)**h
  out.append(P.Poly.from_dict(r,(T,E),domain=P.ZZ))
 return V(out)
VR,VP,VL,VQ=[homog(v,n) for v,n in ((R,72),(PV,2),(LV,1),(QV,2))]
def bernrows(p,ny,a,b):
 mats=[{} for k in range(ny+1)]
 for (i,j),v0 in p.as_dict().items():mats[i][j]=F(int(v0),comb(ny,i))
 rows=[]
 for row in mats:
  d=max(row,default=0)
  c=[sum(row.get(j,F(0))*comb(j,i)*a**(j-i)*(b-a)**i for j in range(i,d+1)) for i in range(d+1)]
  rr=[sum(c[j]*F(comb(k,j),comb(d,j)) for j in range(k+1)) for k in range(d+1)]
  j=lcm(*(x.denominator for x in rr))
  rows.append(([int(x*j) for x in rr],j))
 return rows
def split_row(pd):
 A,d=pd;n=len(A)-1;B=[];C=[]
 for k in range(n+1):
  B.append(A[0]<<(n-k));C.append(A[-1]<<(n-k));A=[x+y for x,y in zip(A,A[1:])]
 return (B,d<<n),(C[::-1],d<<n)
def split_eta(rows):
 data=list(map(split_row,rows));return [x[0] for x in data],[x[1] for x in data]
fixed=1<<240
def flo(x):return x.numerator//x.denominator
def ceil(x):return -flo(-x)
def fixscale(B):
 s=max(max(abs(a),abs(b)) for a,b in B)
 return [flo(a/s*fixed) for a,b in B],[ceil(b/s*fixed) for a,b in B],fixed
def splitt(pd):
 a,b,D=pd
 (p,r),(q,s)=split_row((a,D)),split_row((b,D))
 assert p[1]==q[1] and r[1]==s[1]
 return (p[0],q[0],p[1]),(r[0],s[0],r[1])
def hull(pd):
 a,b,d=pd;return F(min(a),d),F(max(b),d)
def sqrt_box(x):
 z=1<<180;n=isqrt(x.numerator*z*z//x.denominator);return F(n,z),F(n+1,z)
mQ=1<<900
def bounds_1D(pt,depth):
 lo=hi=0
 if any(min(q[0])<=0 for q in pt[1:]):return None
 def signed_times(a,b,c,d):return min(a*c,a*d,b*c,b*d),max(a*c,a*d,b*c,b*d)
 def Kbox(w,A,L,Q):
  al,ah=A;ll,lh=L;ql,qh=Q
  dl=al**19*ll**15*ql**12*sqrt_box(al)[0]
  dh=ah**19*lh**15*qh**12*sqrt_box(ah)[1]
  assert dl>0
  return w[0]/dh,w[1]/dl
 def directed_poly_derivative(P,h,d):
  a,b,S=P;n=len(a)-1
  if n<d:return F(0)
  for _ in range(d):
   a,b=[c1-d1 for c1,d1 in zip(a[1:],b)],[c1-d1 for c1,d1 in zip(b[1:],a)]
  return F(max(max(map(abs,a)),max(map(abs,b)))*factorial(n),S*factorial(n-d))/h**d
 def sub(pt,a,b,i):
  nonlocal lo,hi
  if i:
   sh=list(map(splitt,pt));m=(a+b)/2
   sub([x[0] for x in sh],a,m,i-1)
   sub([x[1] for x in sh],m,b,i-1)
  else:
   h=b-a
   nl,nh=hull(pt[0]);ranges=list(map(hull,pt[1:]))
   s0,s1=Kbox((sqrt_box(a*(1-b)**7)[0],sqrt_box(b*(1-a)**7)[1]),*ranges)
   c0=min(nl*s0,nl*s1)*h;c1=max(nh*s0,nh*s1)*h
   if a>0 and b<1:
    # Linear endpoint interpolation for the positive factor K; exact signed Bernstein hat moments.
    ab=[[],[]]
    for x,y,S in pt[1:]:
     ab[0].append((F(x[0],S),F(y[0],S)));ab[1].append((F(x[-1],S),F(y[-1],S)))
    U=Kbox(sqrt_box(a*(1-a)**7),*ab[0])
    V0=Kbox(sqrt_box(b*(1-b)**7),*ab[1])
    L1=1/(2*a)+F(7,2)/(1-b)
    L2=1/(2*a*a)+F(7,2)/(1-b)**2
    for P0,(pa,pb),ep in zip(pt[1:],ranges,(F(39,2),F(15),F(12))):
     q1=directed_poly_derivative(P0,h,1)/pa;q2=directed_poly_derivative(P0,h,2)/pa
     L1+=ep*q1;L2+=ep*(q2+q1*q1)
    err=s1*(L1*L1+L2)*h*h/8
    A,B,dd=pt[0];n=len(A)-1
    ir0=h*F(sum((n+1-j)*x for j,x in enumerate(A)),dd*(n+1)*(n+2))
    ir1=h*F(sum((n+1-j)*x for j,x in enumerate(B)),dd*(n+1)*(n+2))
    il0=h*F(sum((j+1)*x for j,x in enumerate(A)),dd*(n+1)*(n+2))
    il1=h*F(sum((j+1)*x for j,x in enumerate(B)),dd*(n+1)*(n+2))
    Llo,Lhi=signed_times(ir0,ir1,*U);Rlo,Rhi=signed_times(il0,il1,*V0)
    mass=h*F(sum(max(abs(x),abs(y)) for x,y in zip(A,B)),dd*(n+1))
    c0=max(c0,Llo+Rlo-err*mass);c1=min(c1,Lhi+Rhi+err*mass)
    assert c0<=c1
   lo+=flo(c0*mQ);hi+=ceil(c1*mQ)
 sub(pt,F(0),F(1),depth)
 return lo,hi
def polyhulls(rows):
 return [[(F(min(a),d),F(max(a),d)) for a,d in r] for r in rows]
def intervaldata(poly,n):
 return [bernrows(p,n,start,finish) for p in poly.a]
def mulbounds(a,b,c,d):return min(a*c,a*d,b*c,b*d),max(a*c,a*d,b*c,b*d)
def qb(a,b,k):
 if k==0:return F(1),F(1)
 if k%2:return a**k,b**k
 return (F(0) if a<=0<=b else min(a**k,b**k)),max(a**k,b**k)
def combine(h,n,qA,qB,tail):
 out=[]
 powers=[qb(qA,qB,k) for k in range(KJET+1)]
 for i,t in enumerate(zip(*h)):
  lo=hi=F(0)
  for (a,b),(c,d) in zip(t,powers):
   A,B=mulbounds(a,b,c,d);lo+=A;hi+=B
  z=tail[i]/comb(n,i) if tail else F(0)
  out.append((lo-z,hi+z))
 return fixscale(out)
def qcover(hulls,A,B,tail,dep,qdep):
 q0=[combine(p,n,A,B,T0) for p,n,T0 in zip(hulls,(72,2,1,2),(tail,None,None,None))]
 res=bounds_1D(q0,dep)
 if res and res[0]>0:return [(A,B,dep)]
 if not qdep:return []
 mid=(A+B)/2
 l=qcover(hulls,A,mid,tail,dep,qdep-1)
 if not l:return []
 r=qcover(hulls,mid,B,tail,dep,qdep-1)
 return l+r if r else []
def splitdata(ds):
 rr=[]
 for poly in ds:
  z=list(map(split_eta,poly));rr.append(([a for a,b in z],[b for a,b in z]))
 return [a for a,b in rr],[b for a,b in rr]

# Absolute comparator uses identical physics and denominator clearing in the two charts.
def combine_scaled(h,n,qA,qB,tail):
 out=[]
 powers=[qb(qA,qB,k) for k in range(KJET+1)]
 for i,t in enumerate(zip(*h)):
  lo=hi=F(0)
  for (a,b),(c,d) in zip(t,powers):
   A,B=mulbounds(a,b,c,d);lo+=A;hi+=B
  z=tail[i]/comb(n,i) if tail else F(0)
  out.append((lo-z,hi+z))
 scale=max(max(abs(a),abs(b)) for a,b in out)
 return fixscale(out),scale
def restored(hulls,qA,qB,tail,depth):
 D=[combine_scaled(p,n,qA,qB,r) for p,n,r in zip(hulls,(72,2,1,2),(tail,None,None,None))]
 scales=[s for p,s in D];res=bounds_1D([p for p,s in D],depth)
 if res is None:return None
 l,h=[F(x,mQ) for x in res]
 R0,A0,L0,Q0=scales
 rt0,rt1=sqrt_box(A0)
 assert rt0>0
 a=R0/(A0**19*rt1*L0**15*Q0**12)
 b=R0/(A0**19*rt0*L0**15*Q0**12)
 return mulbounds(l,h,a,b)
def lg(x):
 assert x>0
 j=x.numerator.bit_length()-x.denominator.bit_length()
 return j if x>=F(2)**j else j-1
# Tail at epsilon=0, same fixed integer/basis normalizations as the small chart below.
start=finish=F(0)
tail0=list(map(min,zip(*[shape_tail(False,r,start,finish) for r in (F(1,8),F(1,4),F(1,2),F(1),F(2))])))
D0=[polyhulls(intervaldata(v,n)) for v,n in zip((R,PV,LV,QV),(72,2,1,2))]
upper_faces=[]
for j in range(4):
 a=-delta+j*delta/2;b=a+delta/2
 out=restored(D0,a,b,tail0,8)
 assert out is not None
 upper_faces.append(max(map(abs,out)))
tail_scale=F(2,3)/(800*sqrt_box(F(800))[0])
upper_mass=tail_scale*max(upper_faces)
assert upper_mass>0
print('physical positive weighted tail upper power2',lg(upper_mass)+1,flush=True)
# Selected finite negative boxes in eta with the exact W dW factor transformed.
total=F(0)
for start,finish in ((F(1,9),F(2,9)),(F(2,9),F(4,9)),(F(4,9),F(8,9))):
 tail=list(map(min,zip(*[shape_tail(True,r,start,finish) for r in (F(1,8),F(1,4),F(1,2),F(1),F(2),1/finish,1/(2*finish))])))
 D=[intervaldata(v,n) for v,n in zip((VR,VP,VL,VQ),(72,2,1,2))]
 todo=[(start,finish,0,D)];used=[];segment=F(0)
 while todo:
  a,b,j,bs=todo.pop()
  # Force a modest shape refinement before accepting a mass lower.
  res=restored(list(map(polyhulls,bs)),-delta,delta,tail,7) if j>=2 else None
  if res and res[0]>0:
   m=a*a*sqrt_box(1-b)[0]*(b-a)*res[0]
   assert m>0
   segment+=m;used.append((a,b))
  elif j<6:
   l,r=splitdata(bs);c=(a+b)/2
   todo.append((c,b,j+1,r));todo.append((a,c,j+1,l))
  else:
   print('unsigned finite sub-box skipped',a,b,flush=True)
 assert segment>0
 total+=segment
 print('certified physical negative lower mass',start,finish,len(used),'power2',lg(segment),flush=True)
print('absolute negative/tail lower ratio power2',lg(total/upper_mass),flush=True)
if total>upper_mass:
 print('PASS genuine practical angular wedge integrated signed negativity and uniform negative weighted ray integral',flush=True)
else:
 print('INCONCLUSIVE signed negative lower does not beat positive upper; no integral sign inferred',flush=True)
print('wall seconds',round(time.monotonic()-begin_monotonic,3),'peak RSS KiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
