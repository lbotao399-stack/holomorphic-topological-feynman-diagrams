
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
WIDTH=int(argv[2]) if len(argv)>2 else 1000000001
CROSS=int(argv[3]) if len(argv)>3 else 1
M0=C*S.diag(*[WIDTH if j in (18,20) else (CROSS if j==e else (D if j in I or j==16 else 1000)) for j in range(len(E))])*C.T
Ci=C[:,I]


from itertools import combinations
from functools import lru_cache
P=1000003

m=2;r=1;h=5;Max=8
from math import comb
xi0=1000
base=[S.Rational(1,xi0) if j==e else (S.Integer(1000) if j in I or j==16 else S.Integer(1)) for j in range(17)]+[1]*4
phi=S.Matrix([int(j in A) for j in range(11)])
j0=S.diag(*[1/S.Rational(x) for x in base])*B*phi
Co=C[:8,:17]
old=[j for j in range(17) if j!=16]
new=[18,20]
Ce=Co[:,e]
A0=Co*S.diag(*[base[j] if j!=e else 0 for j in range(17)])*Co.T
AA=A0+Ce*Ce.T
a0=A0.det();d0=AA.det()-a0
assert a0>0 and d0>0
def mm(z):
 z=S.Rational(z)
 return int(z.p)*pow(int(z.q),-1,P)%P
def det(A):
 V=[[mm(t) for t in row] for row in A.tolist()]
 d=1
 for j in range(len(V)):
  i=next((i for i in range(j,len(V)) if V[i][j]),None)
  if i is None:return 0
  if i!=j:V[i],V[j]=V[j],V[i];d=-d
  x=V[j][j];d=d*x%P
  inv=pow(x,-1,P)
  for i in range(j+1,len(V)):
   a=V[i][j]*inv%P
   if a: V[i][j:]=[(z-a*t)%P for z,t in zip(V[i][j:],V[j][j:])]
 return d%P
minors=[]
for js in combinations(old,8):
 ms=tuple(k for k in old if k not in js)
 sign=(-1)**sum(i>j for i in ms for j in js)
 d1=det(Co[:,js])
 if not d1:continue
 d2=det(Co[:,ms])
 if d2:minors.append((js,ms,sign*d1*d2%P))


ABC=A0.inv()*a0
UU=Co.T*ABC*Co
TT=list(UU[:,e]); d0=TT[e]
assert all(x==int(x) for x in list(UU))
a0,d0=int(a0),int(d0)
UU=[[int(UU[i,j]) for j in range(17)] for i in range(17)]
TT=list(map(int,TT))
baseCut=[] 
for j in range(17):baseCut.append(int(j0[j]) if j!=e else None)
# Determinants of elementary old signed cut/cycle minors are integral, so residues are enough only after a priori Hadamard bound.
# Each column is 0,±1 in dimension 8. The product of two 8x8 determinant bounds is 8^8<16.8 million,
# use exact independent 2nd mod if converting. Easier compute exact determinant for all 1240 candidate nonzero pairs.
# Recover individual determinant signs from the cycle matrix's TU identity: the fundamental chord submatrix is unimodular.
# Independently verify exact sign products on the candidate set using Bareiss via DomainMatrix.
from sympy.polys.matrices import DomainMatrix
newmin=[]
for js,ms,q in minors:
 sg=(-1)**sum(i>j for i in ms for j in js)
 dm=int(DomainMatrix.from_Matrix(Co[:,js]).det())*int(DomainMatrix.from_Matrix(Co[:,ms]).det())*sg
 assert dm%P==q
 newmin.append((js,ms,dm))
assert len(newmin)==1240
from math import comb, factorial
mom=[sum(S.Rational(comb(k,j)*xi0**(k-j)*(2**(j+2)-2),(j+1)*(j+2)) for j in range(k+1)) for k in range(9)]
dc=a0*d0

from itertools import product
Act=[E.index(j) for j in [(0,8),(1,2),(2,3),(5,6)]]
Base=A0-1000*sum((Co[:,i]*Co[:,i].T for i in Act),S.zeros(8))
def plane(vals):
 X=Base+sum((t*Co[:,k]*Co[:,k].T for t,k in zip(vals,Act)),S.zeros(8))
 a=X.det(); K=Co.T*X.inv()*Co
 d=a*K[e,e]
 U=K*a
 V=(K-K[:,e]*K[e,:]/K[e,e])*d
 return a,d,U,V
rr=S.Rational(13,32); lo=S.Rational(9,10); hi=S.Rational(11,10)
H=[S.Integer(0)]*17; R=[S.Integer(0)]*17
B=S.zeros(17);Jmax=0;Jinv=0;amin=None
for i in range(4):
 for cc0 in product((lo,hi),repeat=3):
  u=list(cc0);u.insert(i,S.Integer(1));v=u[:];v[i]+=1
  a,d,U,V=plane(u);ap,dp,Up,Vp=plane(v);ap-=a;dp-=d;Up-=U;Vp-=V
  aLo=a-rr*abs(ap);dLo=d-rr*abs(dp)
  assert aLo>0 and dLo>0
  amin=aLo if amin is None else min(amin,aLo)
  Jinv=max(Jinv,(a+rr*abs(ap))/dLo);Jmax=max(Jmax,(d+rr*abs(dp))/aLo)
  for s in range(16):
   H[s]=max(H[s],(abs(U[s,e])+rr*abs(Up[s,e]))/aLo)
   R[s]=max(R[s],(abs(U[s,e])+rr*abs(Up[s,e]))/dLo)
   for t in range(s+1,16):
    bb=max((abs(U[s,t])+rr*abs(Up[s,t]))/aLo,(abs(V[s,t])+rr*abs(Vp[s,t]))/dLo)
    B[s,t]=B[t,s]=max(B[s,t],bb)
K=10**18
def UP(x):
 x=S.Rational(x);return S.Rational(int(S.ceiling(x*K)),K)
def sqrtlo(q):
 q=S.Rational(q);return S.Rational(isqrt(int(q.p)*K*K//int(q.q)),K)
from math import isqrt
# All factors rounded upward at a common scale for inexpensive exact positive sums.
HH=list(map(UP,H));RR=list(map(UP,R))
YY=[UP(abs(j0[j])+HH[j]+1002*RR[j]) if j!=e else UP(1002+Jmax) for j in range(16)]
BV=[[UP(B[i,j]) if i!=e and j!=e else HH[j if i==e else i] for j in range(16)] for i in range(16)]
from functools import lru_cache
@lru_cache(None)
def haf(S0):
 if not S0:return 1
 i,*S=S0
 return sum(BV[i][j]*haf(tuple(S[:k]+S[k+1:])) for k,j in enumerate(S))
HHsum=0
for src,ms,s in newmin:
 Htot=haf(ms)
 for i,j in combinations(ms,2):
  if i==e:w=HH[j]
  elif j==e:w=HH[i]
  else:w=min(RR[i]*HH[j],RR[j]*HH[i])
  Htot+=2*w*haf(tuple(x for x in ms if x not in (i,j)))
 HHsum+=abs(s)*S.prod(YY[i] for i in src)*Htot
M=HHsum*S.Rational(2,5)*Jinv/(amin*sqrtlo(amin))
U0=S.ceiling(M*10**18)/S.Integer(10**18)
print('amin, max J, max inverse J',float(amin),float(Jmax),float(Jinv))
print('h ratio maxima',list(map(float,R[:16])))
assert U0==S.Rational(21236503186857,10**18)
print('actual entrywise rigorous M',U0,M.evalf(24))
for n in range(6,17):
 err=16*S.Rational(1,5)**4*U0/(7*8**(2*n-1))
 print('gauss n/err',n,err.evalf(12))
