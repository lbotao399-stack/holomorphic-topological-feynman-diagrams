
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

KJET=2
sumabs=sum(map(abs,U[0]))
# Raw dual evaluations pack coefficients of d=q−1 to order 2 in a balanced power-of-two base.
def raw_dual(a,b):
 y=[b,a,1,1]; vv=[z*KDEN for z in y]; dd=[0,0,0,KDEN]
 lt=[sum(int(D[i][j]*KDEN)*y[j] for j in range(4)) for i in range(4)]
 ld=[int(D[i][3]*KDEN) for i in range(4)]
 bound=32*sumabs*prod((abs(lt[i])+abs(ld[i])+2*(abs(vv[i])+abs(dd[i])))**6 for i in range(4))
 base=1<<(bound.bit_length()+2); modulus=base**(KJET+1)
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
  for j in range(KJET+1):
   v=r%base
   if v>=base//2:v-=base
   assert abs(v)<=bound
   A.append(v)
   r=(r-v)//base
  return A
 return list(map(unpack,out))

n=24;fn=factorial(n)
rows={(i,j):raw_dual(i,j) for i in range(n+1) for j in range(n-i+1)}
print('325 exact transverse raw jets',flush=True)
bx=[Z1];by=[Z1]
for i in range(n):bx.append(bx[-1]*pol(T-i));by.append(by[-1]*pol(E-i))
cf=[[Z0]*(KJET+1) for _ in range(7)]
for i in range(n+1):
 for j in range(n-i+1):
  fac=factorial(i)*factorial(j);assert fn%fac==0
  diff=[[0]*(KJET+1) for _ in range(7)]
  for h in range(i+1):
   for k in range(j+1):
    sign=(-1)**(i+j-h-k)*comb(i,h)*comb(j,k);r=rows[h,k]
    for a in range(7):
     for b in range(KJET+1):diff[a][b]+=r[a][b]*sign
  weight=bx[i]*by[j]*(fn//fac)
  for a in range(7):
   for b in range(KJET+1):cf[a][b]+=weight*diff[a][b]
for i,j in ((25,0),(1,24),(7,19),(0,25)):
 target=raw_dual(i,j)
 assert [[int(f.eval({T:i,E:j})) for f in r] for r in cf]==[[fn*x for x in r] for r in target]
print('three transverse channels and four off-grid checks complete',flush=True)
# Exact signed Kronecker multiplication in the two retained polynomial axes.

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
  b=V(b)
  return V([sum((pmul(a.a[j],b.a[i-j]) for j in range(i+1)),Z0) for i in range(KJET+1)])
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
NV=2*R.de()*PV*LV*QV-R*(39*PV.de()*LV*QV+30*PV*LV.de()*QV+24*PV*LV*QV.de())
assert all(p.total_degree()<=72-j for j,p in enumerate(R.a))
assert all(p.total_degree()<=76-j for j,p in enumerate(NV.a))
print('exact signed F6 and derivative q jets ready',flush=True)


uu=P.Matrix([1-E,T,E,E*(1+d)])
Ps=Qp(sum(P.prod(Dmat[i,j] for i,j in S)*P.prod(uu[i]**(sum(i in edge for edge in S)-1) for i in range(4)) for S in trees))
Ls=Qp((uu.T*kvec)[0]);Qs=Qp((uu.T*Dmat*uu)[0])
sm=list(map(norm,(Ps,Ls,Qs)))
lsv=[norm(Qp(KDEN*x)) for x in Dmat*uu];wsv=[norm(Qp(KDEN*x)) for x in uu]
gs=[a+2*b for a,b in zip(lsv,wsv)];hs=[2*b for b in wsv]
def detS(key):
 return sum(abs(int(v[key][m]))*prod(gs[i] if m>>i&1 else hs[i] for i in range(4)) for m in range(16))
MS=(factorial(24)*32*sum(map(abs,U[0]))*prod(a**6 for a in gs)
   *bin_majorant(-F(3,2))*detS('a')**6*bin_majorant(-F(7))*detS('d')**6)
sp=min(star(0),star(1),star(2))/3
sl=min(fq(kvec[i]) for i in range(3))
sq=min(fq(Dmat[i,i]) for i in range(3))/3
assert min(sp,sl,sq)>0
invS=1/(sp**19*min(sp,F(1))*sl**15*sq**12)
shapeLipS=MS*invS*(72+39*sm[0]/sp+15*sm[1]/sl+24*sm[2]/sq)
lowerS=F(1,1<<92)/(max(1,sm[0])**20*max(1,sm[1])**15*max(1,sm[2])**12)

def per_y(poly,N):
 tbl=[{} for _ in range(N+1)]
 for (i,j),v0 in poly.as_dict().items():tbl[i][j]=int(v0)
 return tbl
def eball(row,cp,rp):
 if not row:return F(0),F(0)
 a=[F(0)]*(max(row)+1)
 for k,c in row.items():
  for j in range(k+1):a[j]+=c*comb(k,j)*cp[k-j]
 er0=sum(abs(d)*rp[j] for j,d in enumerate(a) if j>0)
 return a[0]-er0,a[0]+er0
intervals=[(F(j,40),F(j+1,40)) for j in range(4)]+[(F(1,10),F(1,8))]
dr=[]
for a,b in intervals:
 ce,er=(a+b)/2,(b-a)/2
 cp=[ce**i for i in range(77)];rp=[er**i for i in range(77)]
 dr.append([[eball(r,cp,rp) for r in per_y(p,76)] for p in NV.a])
assert min(x for seq in dr for x,y in seq[0])>0
def derivative_ok(k):
 d=F(1,1<<k);tail=Nmaj*d**3
 return all(m[0]>max(map(abs,p))*d+max(map(abs,q))*d*d+tail for arr in dr for m,p,q in zip(*arr))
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
def bernrows(p,ny):
 mats=[{} for k in range(ny+1)]
 for (i,j),v0 in p.as_dict().items():mats[i][j]=F(int(v0),comb(ny,i))
 rows=[]
 for row in mats:
  b=max(row,default=0)
  rr=[sum(row.get(j,F(0))*F(8,9)**j*F(comb(k,j),comb(b,j)) for j in range(k+1)) for k in range(b+1)]
  d=lcm(*(x.denominator for x in rr))
  rows.append(([int(x*d) for x in rr],d))
 return rows
def split_row(pd):
 A,d=pd;n=len(A)-1;B=[];C=[]
 for k in range(n+1):
  B.append(A[0]<<(n-k));C.append(A[-1]<<(n-k));A=[x+y for x,y in zip(A,A[1:])]
 return (B,d<<n),(C[::-1],d<<n)
def split_eta(rows):
 data=list(map(split_row,rows));return [x[0] for x in data],[x[1] for x in data]
def three(p,n):
 rs=bernrows(p,n)
 l,r=split_eta(rs)
 a,b=split_eta(l)
 return a,b,r
def hullq(p,d,tail,ny):
  rows=[]
  for i,(a,b,c) in enumerate(zip(*p)):
   ra=F(min(a[0]),a[1]),F(max(a[0]),a[1])
   rb=F(min(b[0]),b[1]),F(max(b[0]),b[1])
   rc=F(min(c[0]),c[1]),F(max(c[0]),c[1])
   dist=max(map(abs,rb))*d+max(map(abs,rc))*d*d+tail/F(comb(ny,i))
   rows.append((ra[0]-dist,ra[1]+dist))
  return rows
allV=[]
for VV,n in ((VR,72),(VP,2),(VL,1),(VQ,2)):
 z=[three(p,n) for p in VV.a]
 allV.append(list(zip(*z)))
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
def bound_integral(pt,depth):
 lo=hi=0
 assert all(min(q[0])>0 for q in pt[1:])
 def sub(pt,a,b,i):
  nonlocal lo,hi
  if i:
   sh=list(map(splitt,pt));m=(a+b)/2
   sub([x[0] for x in sh],a,m,i-1);sub([x[1] for x in sh],m,b,i-1)
  else:
   nl,nh=hull(pt[0]);(al,ah),(ll,lh),(ql,qh)=map(hull,pt[1:])
   dl=al**19*ll**15*ql**12*sqrt_box(al)[0];dh=ah**19*lh**15*qh**12*sqrt_box(ah)[1]
   assert dl>0
   sl,sh=sqrt_box(a*(1-b)**7)[0]/dh,sqrt_box(b*(1-a)**7)[1]/dl
   lo+=flo(min(nl*sl,nl*sh)*(b-a)*mQ);hi+=ceil(max(nh*sl,nh*sh)*(b-a)*mQ)
 sub(pt,F(0),F(1),depth)
 return lo,hi
def small(k):
 d=F(1,1<<k)
 return [bound_integral([fixscale(hullq(P[j],d,tail,Edeg))
  for P,tail,Edeg in zip(allV,(MS*d**3,0,0,0),(72,2,1,2))],5) for j in range(3)]
for n in (120,124,128,136,148,172):
 der=derivative_ok(n)
 tests=small(n)
 print('wider global tube n, derivative, strip bounds lower signs',n,der,[(a>0)-(a<0) for a,b in tests],flush=True)
 if der and all(a>0 for a,b in tests):
  print('PASS global tube at half-width 2^-'+str(n),flush=True);break
else:raise AssertionError('wider global tube not closed')
