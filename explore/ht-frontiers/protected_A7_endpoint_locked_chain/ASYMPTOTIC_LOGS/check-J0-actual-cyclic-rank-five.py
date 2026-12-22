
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
MP=1000003
def pol(c):return P.Poly(c,T,W,domain=P.GF(MP))
Z0=pol(0);Z1=pol(1)
KDEN=lcm(*(u.denominator for row in D for u in row))
ray=(1,T,W,W)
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


n=24
rows={(i,j):at(i,j) for i in range(n+1) for j in range(n-i+1)}
print('nodes done',flush=True)
fx=[pol(factorial(n))];fy=[Z1]
for i in range(n):
 fx.append(fx[-1]*pol(T-i))
 fy.append(fy[-1]*pol(W-i))
cf=[Z0]*7
for i in range(n+1):
 for j in range(n-i+1):
  diff=[0]*7
  for h,k in product(range(i+1),range(j+1)):
   c=(-1)**(i+j-h-k)*comb(i,h)*comb(j,k)
   diff=[a+c*b for a,b in zip(diff,rows[h,k])]
  # n!²/(i!j!) scaling, preserve exact integers.
  basis=fx[i]*fy[j]*(factorial(n)//factorial(i)//factorial(j))
  # factorial division is exact because i+j<=n.
  assert factorial(n)%(factorial(i)*factorial(j))==0
  cf=[p+basis*c for p,c in zip(cf,diff)]
for x,y in ((25,0),(1,24),(7,19)):
 assert [int(p.eval({T:x,W:y})) for p in cf]==[int(pol(factorial(n)**2*z).nth(0,0)) for z in at(x,y)]
print('interpolation done',flush=True)
A=rawj('a');DD=rawj('d');assert DD[0].is_zero
B=DD[1:]+[Z0]
AA=bin_scaled(A,-F(3,2)); BB=bin_scaled(B,-F(7))
R=jmul(jmul(cf,AA,zero=Z0),BB,zero=Z0)[6]
assert (R.degree(T),R.degree(W),R.total_degree())==(72,72,72)


# Rational connection and fixed divisor polynomials, generated independently.
old=sys.argv[:];sys.argv=[old[0],old[3]]
env={}
exec("\nimport re,json,sympy as P,sys\nimport hashlib\nf=open(sys.argv[1]).read()\nassert hashlib.sha256(f.encode()).hexdigest()=='f4cc83763ca8d5dae11f86e8370c02f803ff8eb0b0a8cf563ffb606bb63a7761'\nj=json.loads(re.search(r'const input=(\\{.*?\\});',f).group(1))\nC=P.Matrix(j['C']); I=j['I']; E=0;J=14;active=[2,3,7,12]; th=P.symbols('t')\nZ=P.Matrix.hstack(*C[:,E].T.nullspace())\nF=P.zeros(8)\nfor i in range(17):\n if i in [E,J]: continue\n wt=-1 if i in active else (1000 if i in I or i==16 else 1)\n F+=wt*C[:,i]*C[:,i].T\nA=Z.T*F*Z; u=Z.T*C[:,J]; W=Z.T*C[:,active]\n\nfrom sympy import factor\nSig=P.diag(1,-1,1,-1)\ndef reduced(A,W,u):\n S=W.T*A.inv()*W; K=S.inv(); V=W.T*A.inv()*u\n I=K*V\n d=(u.T*A.inv()*u)[0]-(V.T*K*V)[0]\n return K,I,P.factor(d),P.factor(A.det()/K.det())\n\nW0=C[:,active];u0=C[:,J];E0=C[:,E]\nXX=W0.row_join(E0)\np=XX.gauss_jordan_solve(u0)[0]\nK5=(XX.T*F.inv()*XX).inv()\nT=P.diag(1,-1,1,-1,1)\nprint('p',T*p)\n\nfrom fractions import Fraction\nfrom itertools import permutations\nK5=T*K5*T;D=K5[:4,:4]\nlam={(i,j):P.factor(D[i,j]**2/(D[i,i]*D[j,j])) for i in range(4) for j in range(i+1,4)}\nassert len(set(lam.values()))==6\n\n\nfrom itertools import combinations\nu=P.symbols('u0:4')\ndef tree(E):\n seen={0}\n while True:\n  out=seen|{b for a,b in E if a in seen}|{a for a,b in E if b in seen}\n  if out==seen:return len(seen)==4\n  seen=out\ned=list(combinations(range(4),2))\nS=P.expand(sum(P.prod(D[i,j]*u[i]*u[j] for i,j in E) for E in combinations(ed,3) if tree(E))/P.prod(u))\n\nz,w=P.symbols('z w')\nu0=P.Matrix([1,z,w,w])\nA=P.Poly(S.subs({u[i]:u0[i] for i in range(4)}),z)\nB=P.Poly((u0.T*D*u0)[0],z)\nL=P.Poly((u0.T*K5[:4,4])[0],z)\n\nK=P.QQ.frac_field(w)\ndef pp(e):return P.Poly(e,z,domain=K)\nPP=pp(z*A.as_expr());xx=pp(z);Psi=pp(A.as_expr());LL=pp(L.as_expr());QQ=pp(B.as_expr())\nbasis=[P.Integer(1),z,1/LL.as_expr(),1/QQ.as_expr(),z/QQ.as_expr()]\nfactors=(xx,Psi,LL,QQ)\ndef reduce(expr):\n an,de=P.fraction(P.cancel(expr));aa,dd=pp(an),pp(de)\n gg=P.Integer(0)\n for q in factors:\n  k0=0;rr=dd\n  while rr.rem(q).is_zero:\n   rr=rr.exquo(q);k0+=1\n  br=PP.rem(q).is_zero\n  for k in range(k0,0 if br else 1,-1):\n   dd0=dd.exquo(q**k)\n   if br:\n    pp0=PP.exquo(q);v=(P.Rational(1,2)-k)*pp0*q.diff()\n    b=(aa.rem(q)*dd0.invert(q)*v.invert(q)).rem(q)\n    op=PP*b.diff()+(PP.diff()*P.Rational(1,2)-k*pp0*q.diff())*b\n    pass\n   else:\n    v=-(k-1)*PP*q.diff()\n    b=(aa.rem(q)*dd0.invert(q)*v.invert(q)).rem(q)\n    op=q*(PP*b.diff()+PP.diff()*b*P.Rational(1,2))-(k-1)*PP*q.diff()*b\n    pass\n   aa=(aa-dd0*op).exquo(q)\n   dd=dd.exquo(q)\n H,rr=aa.div(dd)\n assert H.degree()<=1\n rr=rr*(LL*QQ).exquo(dd)\n rL=(rr*QQ.invert(LL)).rem(LL)\n rQ=(rr*LL.invert(QQ)).rem(QQ)\n row=[H.nth(0),H.nth(1),rL.nth(0),rQ.nth(0),rQ.nth(1)]\n assert rr==rL*QQ+rQ*LL\n return row\nCC=[]\nfor f in basis:\n CC.append(reduce(P.diff(f,w)-f*P.diff(PP.as_expr(),w)/(2*PP.as_expr())))\n print(\"row\",len(CC),flush=True)\n# Guard expression from original diagonal detector.\nplain=[P.Poly(z,z),A,B,L]\nguard=P.Poly(A.discriminant()*B.discriminant()*P.prod(P.resultant(q.as_expr(),r.as_expr(),z) for q,r in combinations(plain,2)),w,domain=P.QQ).sqf_part()\nfor row in CC:\n for t in row:\n  de=P.Poly(P.fraction(P.cancel(t))[1],w,domain=P.QQ).sqf_part()\n  assert guard.rem(de).is_zero\nprint('PASS exact rational five-frame connection; denominators supported on Hermite guards')\n",env)
sys.argv=old
CC=env['CC'];w=env['w'];z=env['z'];AA=env['A'];BB=env['B'];LL=env['L']
M=5
j0=(0,)*M
j1=(1,)+(0,)*(M-1)
def js(a):return (a%MP,)+(0,)*(M-1)
def ja(a,b):return tuple((x+y)%MP for x,y in zip(a,b))
def jn(a):return tuple(-x%MP for x in a)
def jm(a,b):return tuple(sum(a[i]*b[k-i] for i in range(k+1))%MP for k in range(M))
def ji(a):
 assert a[0]!=0
 ret=[pow(a[0],-1,MP)]
 for k in range(1,M):ret.append(-ret[0]*sum(a[i]*ret[k-i] for i in range(1,k+1))%MP)
 return tuple(ret)
def jrat(x):
 x=P.Rational(x);return int(x.p)*pow(int(x.q),-1,MP)%MP
def pjet(P0):
 p=P.Poly(P0,w,domain=P.QQ);R=[]
 for k in range(M):
  R.append(jrat(p.eval(1)/factorial(k)));p=p.diff()
 return tuple(R)
def rjet(f):
 a,b=P.fraction(P.cancel(f));return jm(pjet(a),ji(pjet(b)))
def clean(p):
 q=list(p)
 while q and q[-1]==j0:q.pop()
 return q
def addp(a,b):
 n=max(len(a),len(b));return clean([ja(a[i] if i<len(a) else j0,b[i] if i<len(b) else j0) for i in range(n)])
def negp(a):return [jn(x) for x in a]
def scalep(a,c):return clean([jm(x,c) for x in a])
def mulp(a,b):
 if not a or not b:return []
 R=[j0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  if x!=j0:
   for j,y in enumerate(b):
    if y!=j0:R[i+j]=ja(R[i+j],jm(x,y))
 return clean(R)
def powp(a,k):
 r=[j1]
 while k:
  if k&1:r=mulp(r,a)
  k//=2
  if k:a=mulp(a,a)
 return r
def divmodp(a,b):
 a=clean(a);b=clean(b);assert b
 if len(a)<len(b):return [],a
 c=[j0]*(len(a)-len(b)+1);lead=ji(b[-1])
 for k in range(len(c)-1,-1,-1):
  c[k]=jm(a[k+len(b)-1],lead)
  for j,y in enumerate(b):a[k+j]=ja(a[k+j],jn(jm(c[k],y)))
 return clean(c),clean(a[:len(b)-1])
def ex(a,b):
 q,r=divmodp(a,b);assert not r
 return q
def rem(a,b):return divmodp(a,b)[1]
def dert(a):return clean([jm(js(i),a[i]) for i in range(1,len(a))])
def monic(q):return scalep(q,ji(q[-1]))
def inv(a,q):
 a=rem(a,q);k=len(q)-1
 A=a[0] if a else j0
 if k==1:return [ji(A)]
 assert k==2
 B=a[1] if len(a)>1 else j0;c,d=q[:2]
 det=ja(ja(jm(A,A),jn(jm(d,jm(A,B)))),jm(c,jm(B,B)))
 u=ji(det)
 return clean([jm(ja(A,jn(jm(d,B))),u),jn(jm(B,u))])
def zp(poly):return [rjet(poly.nth(i)) for i in range(poly.degree()+1)]
Ps=zp(AA);L=monic(zp(P.Poly(LL,z)));Q=monic(zp(BB));Pm=monic(Ps)
Pcy=[j0]+Ps
Fpoly=[[0]*M for _ in range(73)]
for (i,j),c in R.terms():
 for k in range(min(M-1,j)+1):Fpoly[i][k]=(Fpoly[i][k]+int(c)*comb(j,k))%MP
N=[j0]+list(map(tuple,Fpoly))
den=mulp(mulp(powp(Pm,19),powp(L,15)),powp(Q,12))
for q,k0,branch in ((Pm,19,True),(L,15,False),(Q,12,False)):
 for k in range(k0,0 if branch else 1,-1):
  d0=ex(den,powp(q,k))
  if branch:
   p0=ex(Pcy,q)
   z0=scalep(mulp(p0,dert(q)),js((pow(2,-1,MP)-k)%MP))
   b=rem(mulp(mulp(rem(N,q),inv(d0,q)),inv(z0,q)),q)
   op=addp(mulp(Pcy,dert(b)),mulp(addp(scalep(dert(Pcy),js(pow(2,-1,MP))),scalep(mulp(p0,dert(q)),js(-k))),b))
  else:
   z0=scalep(mulp(Pcy,dert(q)),js(1-k))
   b=rem(mulp(mulp(rem(N,q),inv(d0,q)),inv(z0,q)),q)
   op=addp(mulp(q,addp(mulp(Pcy,dert(b)),scalep(mulp(dert(Pcy),b),js(pow(2,-1,MP))))),scalep(mulp(mulp(Pcy,dert(q)),b),js(1-k)))
  N=ex(addp(N,negp(mulp(d0,op))),q);den=ex(den,q)
H,rr=divmodp(N,den);assert len(H)<=2
rr=mulp(rr,ex(mulp(L,Q),den))
pL=rem(mulp(rr,inv(Q,L)),L);pQ=rem(mulp(rr,inv(L,Q)),Q)
assert rr==addp(mulp(pL,Q),mulp(pQ,L))
def get(a,i):return a[i] if i<len(a) else j0
# Convert 1/monic L,Q into the actual connection basis.
Lin=ji(rjet(P.Poly(LL,z).LC()));Qin=ji(rjet(BB.LC()))
# 1/monic = lineage LC / actual, NOT inverse.
Lin=ji(Lin);Qin=ji(Qin)
row=[get(H,0),get(H,1),jm(get(pL,0),Lin),jm(get(pQ,0),Qin),jm(get(pQ,1),Qin)]
A=[[rjet(x) for x in line] for line in CC]
vec=[]
for i in range(5):
 vec.append([v[0] for v in row])
 if i==4:break
 Qv=[]
 for k in range(5):
  x=tuple((j+1)*row[k][j+1]%MP if j+1<M else 0 for j in range(M))
  for j in range(5):x=ja(x,jm(row[j],A[j][k]))
  Qv.append(x)
 row=Qv
mat=[r[:] for r in vec];det=1
for i in range(5):
 j=next((k for k in range(i,5) if mat[k][i]),None)
 if j is None:det=0;break
 if j!=i:mat[i],mat[j]=mat[j],mat[i];det=-det
 pivot=mat[i][i];det=det*pivot%MP
 for j in range(i+1,5):
  c=mat[j][i]*pow(pivot,-1,MP)%MP
  mat[j]=[(a-c*b)%MP for a,b in zip(mat[j],mat[i])]
print('cyclic determinant mod',MP,det%MP,flush=True)
assert det%MP==673250
print('PASS exact modular audit: differential-module cyclic rank is five')
