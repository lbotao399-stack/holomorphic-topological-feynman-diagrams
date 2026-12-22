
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
  for k,b in enumerate(B[:n+1-j]):R[j+k]+=pmul(a,b) if isinstance(a,P.Poly) and isinstance(b,P.Poly) else a*b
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




W0=int(sys.argv[4]);assert W0 in (800,825)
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

ray=(200,200*W0*T,200*W0,W0*(200+E))
ll=[pol(sum(int(D[i][j]*KDEN)*ray[j] for j in range(4))) for i in range(4)]
ww=[pol(x*KDEN) for x in ray]
def at(a,b):
 z={T:a,E:b}
 lt=[int(x.eval(z)) for x in ll];wt=[int(x.eval(z)) for x in ww]
 bs=[[jmul(jp([-wt[i],wt[i]],6-k),jp([lt[i]+wt[i],-wt[i]],k)) for k in range(7)] for i in range(4)]
 N=[[sum(U[0][k+j]*bs[3][j][i] for j in range(7)) for i in range(7)] for k in range(0,2401,7)]
 for ax in (2,1,0):
  R=[]
  for i in range(0,len(N),7):
   R.append([sum(N[i+j][h]*bs[ax][j][k-h] for j in range(7) for h in range(k+1)) for k in range(7)])
  N=R
 assert len(N)==1
 return jmul(N[0],jp([-1,1],5))
n=24
rows={(i,j):at(i,j) for i in range(n+1) for j in range(n-i+1)}
print('raw 325 scalar nodes complete',flush=True)
bx=[Z1];by=[Z1]
for i in range(n):bx.append(bx[-1]*pol(T-i));by.append(by[-1]*pol(E-i))
cf=[Z0]*7;fn=factorial(n)
for i in range(n+1):
 for j in range(n-i+1):
  fac=factorial(i)*factorial(j)
  assert fn%fac==0
  diff=[0]*7
  for h in range(i+1):
   for k in range(j+1):
    sign=(-1)**(i+j-h-k)*comb(i,h)*comb(j,k)
    diff=[a+sign*b for a,b in zip(diff,rows[h,k])]
  weight=bx[i]*by[j]*(fn//fac)
  cf=[a+c*weight for a,c in zip(cf,diff)]
for i,j in ((25,0),(1,24),(7,19),(0,25)):
 assert [int(x.eval({T:i,E:j})) for x in cf]==[fn*x for x in at(i,j)]
print('integer mixed interpolation plus four holdouts complete',flush=True)
A=rawj('a');DD=rawj('d');assert DD[0].is_zero
B=DD[1:]+[Z0]
R=jmul(jmul(cf,bin_scaled(A,-F(3,2)),zero=Z0),bin_scaled(B,-F(7)),zero=Z0)[6]
assert R.total_degree()==72
u=P.Matrix(ray);Dmat=K[:4,:4];kvec=K[:4,4]
from itertools import combinations
def tree(E1):
 S={0}
 while True:
  W=S|{b for a,b in E1 if a in S}|{a for a,b in E1 if b in S}
  if W==S:return len(W)==4
  S=W
edges=list(combinations(range(4),2))
qPsi=P.Poly(P.cancel(sum(P.prod(Dmat[i,j]*u[i]*u[j] for i,j in S) for S in combinations(edges,3) if tree(S))/P.prod(u)),T,E,domain=P.QQ)
qL=P.Poly((u.T*kvec)[0],T,E,domain=P.QQ)
qQ=P.Poly((u.T*Dmat*u)[0],T,E,domain=P.QQ)
def toZ(poly):
 d,pp=poly.clear_denoms(convert=True)
 return pp
Psi,L,Q=map(toZ,(qPsi,qL,qQ))
assert all(a.degree(T)==b for a,b in zip((Psi,L,Q),(2,1,2)))
from math import isqrt
# q uniform box: q=1+h/200, -1<=h<=1, y compactification.
def bernrows(p,ny):
 mats=[{} for k in range(ny+1)]
 for (i,j),v in p.as_dict().items():mats[i][j]=F(int(v),comb(ny,i))
 rows=[]
 for row in mats:
  b=max(row,default=0)
  c=[sum(row.get(j,F(0))*comb(j,i)*(-1)**(j-i)*2**i for j in range(i,b+1)) for i in range(b+1)]
  rr=[sum(c[j]*F(comb(k,j),comb(b,j)) for j in range(k+1)) for k in range(b+1)]
  d=lcm(*(x.denominator for x in rr))
  rows.append(([int(x*d) for x in rr],d))
 return rows
init=[bernrows(p,ny) for p,ny in zip((R,Psi,L,Q),(72,2,1,2))]
# Fix an independent positive normalization per polynomial; its scale has no bearing on sign.
scales=[max(F(abs(x),d) for a,d in poly for x in a) for poly in init]
assert all(s>0 for s in scales)
def split_row(pd):
 A,d=pd;n=len(A)-1; B=[];C=[]
 for k in range(n+1):
  B.append(A[0]<<(n-k));C.append(A[-1]<<(n-k));A=[x+y for x,y in zip(A,A[1:])]
 return (B,d<<n),(C[::-1],d<<n)
def split_eta(rows):
 data=list(map(split_row,rows))
 return [x[0] for x in data],[x[1] for x in data]
fix=1<<240
def flo(x):return x.numerator//x.denominator
def ceil(x):return -flo(-x)
def etahull(rows,s):
    a=[];b=[]
    for h,d in rows:
     a.append(flo(F(min(h),d)/s*fix));b.append(ceil(F(max(h),d)/s*fix))
    return a,b,fix
def splitt(pd):
 a,b,D=pd
 (p,r),(q,s)=split_row((a,D)),split_row((b,D))
 assert p[1]==q[1] and r[1]==s[1]
 return (p[0],q[0],p[1]),(r[0],s[0],r[1])
def hull(pd):
 a,b,d=pd
 return F(min(a),d),F(max(b),d)
def sqrt_box(x):
 z=1<<180;n=isqrt(x.numerator*z*z//x.denominator)
 return F(n,z),F(n+1,z)
mQ=1<<900

print('full signed endpoint polynomial ready',W0,flush=True)
from math import isqrt
def bound_integral(pt,depth):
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
wanted=1 if W0==800 else -1
stack=[(0,0,init)]; good=[];bad=[]
while stack:
 j,k,polys=stack.pop()
 q0=[etahull(p,s) for p,s in zip(polys,scales)]
 got=None
 for dep in ((6,8,10) if j>=3 else (6,8)):
  result=bound_integral(q0,dep)
  if result and (result[0]>0 if wanted==1 else result[1]<0):
   got=(j,k,dep);break
 if got:
  good.append(got);print('certified h cell',W0,got,flush=True);continue
 if j>=5:bad.append((j,k));continue
 sp=list(map(split_eta,polys))
 stack.append((j+1,2*k+1,[x[1] for x in sp]));stack.append((j+1,2*k,[x[0] for x in sp]))
print("exact endpoint q=[199/200,201/200] coverage",W0,good,bad,flush=True)
assert sum(F(1,1<<j) for j,k,d in good)+sum(F(1,1<<j) for j,k in bad)==1
if not bad:print("PASS whole half-percent endpoint q interval",W0,flush=True)
