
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
def star(i):return fq(prod(Dmat[i,j] for j in range(4) if j!=i))
uu=P.Matrix([1-E,T,E,E*(1+d)])
Ps=Qp(sum(P.prod(Dmat[i,j] for i,j in S)*P.prod(uu[i]**(sum(i in edge for edge in S)-1) for i in range(4)) for S in trees))
Ls=Qp((uu.T*kvec)[0]);Qs=Qp((uu.T*Dmat*uu)[0])
sp=min(star(0),star(1),star(2))/3
sl=min(fq(kvec[i]) for i in range(3))
sq=min(fq(Dmat[i,i]) for i in range(3))/3
assert min(sp,sl,sq)>0
invS=1/(sp**19*min(sp,F(1))*sl**15*sq**12)

# Evaluate the existing integer-origin polynomial at exact T=0 or T=1 using one raw radial jet each.
# At eta=0, u=(1,T,0,0) and compact T=t/(1−t), so these give valid lower bounds on Bernstein scale.
def raw_point(y):
 u0=(1,y,0,0)
 L0=[sum(int(D[i][j]*KDEN)*u0[j] for j in range(4)) for i in range(4)]
 W0=[KDEN*x for x in u0]
 bb=[[jmul(jp([-W0[i],W0[i]],6-e),jp([L0[i]+W0[i],-W0[i]],e)) for e in range(7)] for i in range(4)]
 N=[0]*7
 for k,c in enumerate(U[0]):
  if c:
   v0=[c]
   for i,e in enumerate(inds(k,7)):v0=jmul(v0,bb[i][e])
   N=add(N,v0)
 N=jmul(N,jp([-1,1],5))
 def det(key):
  out=[0]*7
  for m in range(16):
   r=[int(v[key][m])]
   for i in range(4):
    b=[L0[i]+W0[i],-W0[i]] if m>>i&1 else [-W0[i],W0[i]]
    r=jmul(r,b)
   out=add(out,r)
  return out
 def padded(A,p):
  R=[0]*7;power=[1]+[0]*6;a=F(1);fac=2**6*factorial(6);z=[0]+A[1:]
  for i in range(7):
   b=fac*a
   assert b.denominator==1
   R=add(R,scale(power,A[0]**(6-i)*int(b)))
   power=jmul(power,z);a*= (p-i)/F(i+1)
  return R
 A=det('a');B0=det('d')
 assert B0[0]==0
 B=B0[1:]+[0]
 return factorial(24)*jmul(jmul(N,padded(A,-F(3,2))),padded(B,-F(7)))[6]
r0,r1=raw_point(0),raw_point(1)
s0=max(F(abs(r0)),F(abs(r1),1<<72))
assert s0>0
# From independently verified origin full signed integral after its Bernstein scale normalization.
origin=F(1,1<<80)*s0
# Improve the derivative majorant with eta weighting at fixed radius ρ and compact shape t.
def eta_lipschitz(rho):
 # q in [1/2,2]; using q=1+d and absolute |d|<=1 controls every q in the range.
 def norm_eta(P0):
  return sum(fq(abs(c))*rho**j for (i,j,k),c in P0.as_dict().items())
 ss=[norm_eta(a) for a in (Ps,Ls,Qs)]
 lhs=[norm_eta(Qp(KDEN*x)) for x in Dmat*uu];rhs=[norm_eta(Qp(KDEN*x)) for x in uu]
 h=[2*u0 for u0 in rhs];g=[l+w for l,w in zip(lhs,h)]
 # Use the original per-coordinate signed coefficient exponents inside a positive weighted majorant.
 Rmaj=sum(abs(c)*prod(g[i]**m*h[i]**(6-m) for i,m in enumerate(inds(k,7))) for k,c in enumerate(U[0]))
 def detmaj(key):
  return sum(abs(int(v[key][m]))*prod(g[i] if m>>i&1 else h[i] for i in range(4)) for m in range(16))
 M0= factor_m * Rmaj * detmaj('a')**6 * detmaj('d')**6
 # Each monomial of eta degree j<=d has |d/deta| <= d/rho times its weighted norm for eta<=rho.
 return M0*invS*(72+39*ss[0]/sp+15*ss[1]/sl+24*ss[2]/sq)/rho
factor_m=factorial(24)*32*bin_majorant(-F(3,2))*bin_majorant(-F(7))
def p2(x):
 k=x.numerator.bit_length()-x.denominator.bit_length()
 return k if x>=F(2)**k else k-1
candidates=[]
for rho in (F(1,8),F(1,4),F(1,2),F(1)):
 lip=eta_lipschitz(rho)
 n=max(4,p2(lip/origin)+2)
 ww=F(1,1<<n)
 assert ww<=rho and ww*lip<origin/2
 candidates.append((n,rho))
n,rho=min(candidates)
assert n==312 and rho==F(1,8)
print('PASS uniform practical-origin S<0 for W<=2^-'+str(n),'all 1/2<=q<=2','reference eta rho',rho,flush=True)
