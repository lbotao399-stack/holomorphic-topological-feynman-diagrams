from itertools import combinations
from functools import lru_cache
import sympy as S
from htk.graph import Graph
E=sorted({(0,1),(1,2),(2,3),(3,4),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),(4,7),(0,8),(8,9),(1,9),(5,8),(4,9)}-{(0,1),(3,4)})+[(3,4)]
A={0,1,2,3,8,9}
I=[e for e,(u,v) in enumerate(E) if (u in A)==(v in A)]
J=[e for e in range(len(E)) if e not in I]
B=S.Matrix(Graph(10,E).incidence()); C=S.Matrix(Graph(10,E).cycle_matrix())
assert len(I)==8
D=1000

e=E.index((0,4));assert e in J
E=E+[(0,10),(4,10),(0,11),(4,11)]
Cp=S.zeros(10,len(E));Cp[:8,:17]=C
for k in range(2):
 Cp[8+k,e]=-1;Cp[8+k,17+2*k]=1;Cp[8+k,18+2*k]=-1
C=Cp
I=I+[18,20]
B=S.Matrix(Graph(12,E).incidence())
assert B.T*C.T==S.zeros(11,10)
assert B[[j for j in range(len(E)) if j not in I],:].rank()==11

for mask in range(1,1<<12):
 nv=mask.bit_count()
 if nv<2: continue
 ec=sum(1 for u,v in E if (mask>>u)&(mask>>v)&1)
 assert ec<=2*nv-3
D=1000000

from sys import argv
WIDTH=1000000001
CROSS=1
M0=C*S.diag(*[WIDTH if j in (18,20) else (CROSS if j==e else (D if j in I or j==16 else 1000)) for j in range(len(E))])*C.T
Ci=C[:,I]
from itertools import product
from math import comb
import sys
P=int(sys.argv[1]) if len(sys.argv)>1 else 1000003
e=E.index((8,9))
assert e in I and e not in [E.index(t) for t in ((0,8),(1,2),(2,3),(5,6))]
deltaM=D*C[:,e]*C[:,e].T
class J:
 __slots__=('a','b','c')
 def __init__(self,a,b=0,c=0):self.a=int(a)%P;self.b=int(b)%P;self.c=int(c)%P
 def __add__(x,y):
  if not isinstance(y,J):y=J(y)
  return J(x.a+y.a,x.b+y.b,x.c+y.c)
 __radd__=__add__
 def __neg__(x):return J(-x.a,-x.b,-x.c)
 def __sub__(x,y):return x+-y
 def __rsub__(x,y):return -x+y
 def __mul__(x,y):
  if not isinstance(y,J):y=J(y)
  return J(x.a*y.a,x.a*y.b+x.b*y.a,x.a*y.c+x.b*y.b+x.c*y.a)
 __rmul__=__mul__
 def __pow__(x,k):
  k=int(k)
  if not k:return J(1)
  v=k*pow(x.a,k-1,P)
  d=0 if k==1 else (k*(k-1)//2)*pow(x.a,k-2,P)
  return J(pow(x.a,k,P),v*x.b,v*x.c+d*x.b*x.b)
 def __bool__(x):return bool(x.a or x.b or x.c)
def rat(x):
 x=S.Rational(x);return int(x.p)*pow(int(x.q),-1,P)%P
A3=[E.index((0,8)),E.index((1,2)),E.index((2,3)),E.index((5,6))]
bits=list(product(range(2),repeat=4))
def adjcube(Mc):
 vals={}
 for b in bits:
  M=Mc-sum((D*C[:,e]*C[:,e].T for e,t in zip(A3,b) if not t),S.zeros(10))
  vals[b]=Ci.T*(M.inv()*M.det())*Ci
 return {b:sum(((-1)**sum(x-y for x,y in zip(b,k))*v for k,v in vals.items() if all(y<=x for x,y in zip(b,k))),S.zeros(10)) for b in bits}
def forms(M0):
 def calc(z,w):
  M=M0-D*(C[:,A3[0]]*C[:,A3[0]].T+C[:,A3[1]]*C[:,A3[1]].T)+(z-1)*D*C[:,A3[2]]*C[:,A3[2]].T+(w-1)*D*C[:,A3[3]]*C[:,A3[3]].T
  Q=D*C[:,A3[0]]*C[:,A3[0]].T;R=D*C[:,A3[1]]*C[:,A3[1]].T
  a=M.det(); b=(M+Q).det()-a; c=(M+R).det()-a
  d=(M+Q+R).det()-a-b-c
  L=D*a*(C[:,A3[0]].T*M.inv()*C[:,A3[1]])[0]
  assert b*c-a*d==L**2
  return (a,b,c,d,L)
 A=calc(0,0); Z=tuple(b-a for a,b in zip(A,calc(1,0))); W=tuple(b-a for a,b in zip(A,calc(0,1)))
 ZW=tuple(d-a-b-c for a,b,c,d in zip(A,Z,W,calc(1,1)))
 return A,Z,W,ZW
forms0,forms1=forms(M0),forms(M0+deltaM)
h=5
nu=S.Rational(2*h+3,2)
const={}
for i,j in product(range(h),repeat=2):
 B=S.factorial(j)/S.prod(nu-k for k in range(1,j+2))
 for k in range(min(i,j)+1):const[i,j,k]=rat(B)*comb(i,k)*rat(S.binomial(j+1-nu,j-k))*(-1)**k%P
dp={(i+j,q):rat(S.binomial(nu-2-i-j,q)) for i,j in product(range(h),repeat=2) for q in range(2*h+1)}

import numpy as np
from collections import defaultdict
tmp0,tmp1=adjcube(M0),adjcube(M0+deltaM)
F0={k:np.array(tmp0[k].tolist(),dtype=object)%P for k in bits}
F1={k:(np.array(tmp1[k].tolist(),dtype=object)-F0[k])%P for k in bits}
def forms_t(t):
 return [(np.array(a,dtype=object)+t*(np.array(b,dtype=object)-np.array(a,dtype=object)))%P for a,b in zip(forms0,forms1)]
def row_reduce(M,cols):
 M=np.array(M,dtype=np.int64);i=0
 for j in range(cols):
  ii=next((k for k in range(i,len(M)) if M[k,j]),None)
  if ii is None: continue
  M[[i,ii]]=M[[ii,i]]
  M[i]=M[i]*pow(int(M[i,j]),-1,P)%P
  A=M[:,j].copy();A[i]=0
  M=(M-A[:,None]*M[i][None,:])%P
  i+=1
 return i,M
dp2={k:int(v) for k,v in dp.items()}; const2={k:int(v) for k,v in const.items()}
def sample(t):
 F={k:(F0[k]+t*F1[k])%P for k in bits}
 @lru_cache(None)
 def haf(I):
  if not I:return {(0,0,0,0):1}
  i,*RR=I;out=defaultdict(int)
  for j,k in enumerate(RR):
   R=haf(tuple(RR[:j]+RR[j+1:]))
   for a in bits:
    x=F[a][i,k]
    if not x:continue
    for b,y in R.items():
     h=tuple(i+j for i,j in zip(a,b));out[h]+=x*y
  return {a:x%P for a,x in out.items() if x%P}
 HH=haf(tuple(range(10)))
 A,Z,W,ZW=forms_t(t); rows=[]
 for w in range(1,54):
  a=(A+w*W)%P; b=(Z+w*ZW)%P
  L=b[4]; g=(a[3]*L-b[3]*a[4])%P
  if not L or not g:continue
  z=-a[4]*pow(L,-1,P)%P
  dd=(a[3]+b[3]*z)%P; bb=(a[1]+b[1]*z)%P; cc=(a[2]+b[2]*z)%P
  HX={}
  for (i,j,k,l),x in HH.items():
   r=HX.setdefault((i,j),[0]*h);r[k]=(r[k]+x*pow(w,l,P))%P
  f=0
  def lin(n,a,b,k):return np.array([comb(n,r)*pow(a,n-r,P)*pow(b,r,P)%P for r in range(min(n,k)+1)],dtype=np.int64)
  for (i,j),co in HX.items():
   co=np.array([sum(co[k]*comb(k,r)*pow(z,k-r,P) for k in range(r,h))%P for r in range(h)],dtype=np.int64)
   dd0=np.array([dp2[i+j,r]*pow(dd,h-1-i-j-r,P)*pow(b[3],r,P)%P for r in range(2*h+1)],dtype=np.int64)
   for k in range(min(i,j)+1):
    base=np.convolve(lin(i-k,-cc,-b[2],2*h),lin(j-k,bb,b[1],2*h))%P
    coeff=np.convolve(np.convolve(co,base)%P,dd0)[2*h-2*k]%P
    f=(f+int(coeff)*const2[i,j,k]*pow(L,2*k-2*h-1,P))%P
  gp=(W[3]*L+ZW[4]*a[3]-ZW[3]*a[4]-W[4]*b[3])%P
  q=g*L%P;qp=(gp*L+g*ZW[4])%P
  B=pow(pow(L,9,P)*pow(g,13,P)%P,-1,P); Bl=(9*ZW[4]*pow(L,-1,P)+13*gp*pow(g,-1,P))%P
  rows.append([B*(q*k*pow(w,k-1,P)+pow(w,k,P)*(qp*pow(2,-1,P)-q*Bl))%P for k in range(35)]+[1,w,f*g%P])
  if len(rows)==37:break
 rk,M=row_reduce(rows,37)
 assert rk==37,(t,rk)
 return int(M[35,-1]),int(M[36,-1])
assert sample(0)=={1000003:(606410,458907),1000033:(725755,610294)}[P]
print("anchor ok",flush=True)

from math import prod
T=S.symbols("T")
ff0=[(1006012025041043032012000000,1007017037050053040015000,-1006007009024018000000,-1005001005017006997),(28056473724559336584361250000,111974475672452728251778000,28056445918948058584166750,84029613921284393473389),(1004010022032037034014001000000,1006021041055075069028003000,-2005005011018009000000000,5011012023028010001)]
aa=[a*T+b for a,b,c,d in ff0]; bb=[c*T+d for a,b,c,d in ff0]
D12,D13,D23=[aa[i]*bb[j]-aa[j]*bb[i] for i,j in [(0,1),(0,2),(1,2)]]
lam=S.cancel(D13*aa[1]/(D12*aa[2]))
N,M=[S.Poly(f,T) for f in S.fraction(lam)]
Ccrit=(N.diff()*M-N*M.diff()).primitive()[1].as_expr()
def valuepoly(e):
 a=[rat(x) for x in S.Poly(e,T).all_coeffs()]
 def ev(x):
  y=0
  for k in a:y=(y*x+k)%P
  return y
 return ev
def jet(e,n):
 out=[valuepoly(e)]
 for i in range(n):
  e=S.diff(e,T);out.append(valuepoly(e))
 return out
nj,mj=jet(N.as_expr(),3),jet(M.as_expr(),3)
hj,kj=jet(aa[2],2),jet(D12,2)
Cj=jet(Ccrit,1);factorj=[jet(e,1) for e in [D12,D13,D23,*aa]]
def div(x,y):return x*pow(int(y)%P,-1,P)%P
def powers(t,n):
 r=[1]
 for i in range(n):r.append(r[-1]*t%P)
 dr=[0]+[(i*r[i-1])%P for i in range(1,n+1)]
 return np.array(r,dtype=np.int64),np.array(dr,dtype=np.int64)
def branch(t):
 val,der=zip(*[[f(t) for f in fs] for fs in factorj])
 c,cd=[x(t) for x in Cj]
 if not all(val) or not c:return
 log=[div(y,x) for x,y in zip(val,der)]
 A0,A1 = [25,21,21,12,12,8],[24,20,20,11,11,7]
 bb0=c*prod(pow(x,i,P) for x,i in zip(val,A0))%P
 bb1=c*prod(pow(x,i,P) for x,i in zip(val,A1))%P
 bl0=div(cd,c)+sum(x*i for x,i in zip(log,A0))
 bl1=div(cd,c)+sum(x*i for x,i in zip(log,A1))
 l1,l2,l3,l4=[0]*4
 f,g=[f(t) for f in nj],[f(t) for f in mj]
 l0=div(f[0],g[0]);l1=div(f[1]-l0*g[1],g[0]);l2=div(f[2]-l0*g[2]-2*l1*g[1],g[0])
 W0=div((1-2*l0)*l1,l0*(1-l0))-div(l2,l1)
 W1=div(-l1*l1,4*l0*(1-l0))
 h,k=[f(t) for f in hj],[f(t) for f in kj]
 h1=div(h[1],h[0]);k1=div(k[1],k[0])
 H=div(-h1-k1,2); Hd=div(-div(h[2],h[0])+h1*h1-div(k[2],k[0])+k1*k1,2)
 a=(-W1+W0*H-H*H+Hd)%P; b=(-W0+2*H)%P
 return bb0,bb1,bl0,bl1,a,b
w=S.symbols("w")
def gauge(t):
 q=S.Poly(1,w,modulus=P);qd=S.Poly(0,w,modulus=P)
 for ai,bi in zip(aa,bb):
  f=S.Poly(ai.subs(T,t)*w+bi.subs(T,t),w,modulus=P)
  fd=S.Poly(S.diff(ai,T)*w+S.diff(bi,T),w,modulus=P)
  q,qd=q*f,qd*f+q*fd
 x=(qd*q.diff().invert(q)).rem(q)
 g=(x*q.diff()-qd-2*q*x.diff()).exquo(2*q)
 return int(g.nth(0))%P,int(g.nth(1))%P

def independent_gauge_anchor():
 qs=S.Poly(S.prod(ai*w+bi for ai,bi in zip(aa,bb)),w)
 q=[S.Poly(qs.as_expr().diff(T,k).subs(T,1),w,modulus=P) for k in range(3)]
 rows=[]
 for ww in range(1,14):
  q0,q1,q2=[int(f.eval(ww))%P for f in q];q0d=int(q[0].diff().eval(ww))%P
  if not q0:continue
  B=pow(q0,-1,P);inv2=pow(2,-1,P)
  R=(-q2*B*inv2+3*q1*q1*B*B*inv2*inv2)%P
  rows.append([(j*pow(ww,j-1,P)*B-pow(ww,j,P)*q0d*B*B*3*inv2)%P for j in range(6)]+[1,ww,R])
 r,m=row_reduce(rows,8);assert r==8 and not any(m[r:,-1])
 a,b=branch(1)[-2:];g0,g1=gauge(1)
 assert tuple(int(e) for e in m[6:8,-1])==((a+b*g0)%P,b*g1%P)
 print("independent gauge anchor",P,a,b,g0,g1,flush=True)
independent_gauge_anchor()

rows=[]
for t in range(1,201):
 B=branch(t)
 if B is None:continue
 bb0,bb1,bl0,bl1,a,b=B
 g0,g1=gauge(t)
 if not g1:continue
 v0,v1=sample(t-1)
 y=div(v1,g1);x=(v0-y*g0)%P
 v,dv=powers(t,172);u,du=powers(t,164)
 V=v*pow(bb0,-1,P)%P;DV=(dv-v*(bl0%P))*pow(bb0,-1,P)%P
 U=u*pow(bb1,-1,P)%P;DU=(du-u*(bl1%P))*pow(bb1,-1,P)%P
 rows.extend([list(DV)+list(a*U%P)+[x],list(V)+list((DU+b*U)%P)+[y]])
 if t in [1,20,80,170,190]:print("sample",t,len(rows),flush=True)
 if len(rows) in (340,360,380,400):
  r,M0_=row_reduce(rows,338)
  extra=int(any(M0_[r:,-1]))
  print("RANK",t,r,r+extra,flush=True)
  if r==338 and extra:break
assert r==338 and extra,(r,extra)
