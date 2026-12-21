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
from sys import argv
P=int(argv[1]) if len(argv)>1 else 1000003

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

a0,d0=map(mm,(a0,d0));assert a0*d0%P
Mom=[sum(comb(k,j)*pow(xi0,k-j,P)*(pow(2,j+2,P)-2)*pow((j+1)*(j+2),-1,P) for j in range(k+1))%P for k in range(Max+1)]
def row(b):
 aa=A0+b*Ce*Ce.T; AA=aa.inv();DD=mm(aa.det())
 assert DD==(a0+d0*b)%P
 returninv=(Ce.T*AA*Ce)[0];Q=1-b*returninv
 yy=[(mm(j0[j]+(Co[:,j].T*AA*Ce)[0]),mm(-b*(Co[:,j].T*AA*Ce)[0])) if j!=e else (mm(returninv),mm(Q)) for j in range(17)]
 K={}
 for i,j in combinations(old+new,2):
  if i<17 and j<17:z=(Co[:,i].T*AA*Co[:,j])[0]
  elif i==e:z=Q
  elif i<17:z=-b*(Co[:,i].T*AA*Ce)[0]
  else:z=-b*Q
  K[i,j]=mm(z)
 @lru_cache(None)
 def haf(H):
  if not H:return 1
  i,*T=H
  return sum(K[i,j]*haf(tuple(T[:a]+T[a+1:])) for a,j in enumerate(T))%P
 J=[0]*(Max+1)
 for js,ms,s in minors:
  coef=s*haf(ms+tuple(new))%P
  if not coef:continue
  f=[coef]
  for j in js:
   a1,b1=yy[j]
   f=[(a1*x+b1*y)%P for x,y in zip(f+[0],[0]+f)]
  J=[(x+y)%P for x,y in zip(J,f)]
 J=[x*pow(DD,h+Max,P)*pow(b,-r,P)%P for x in J]
 return J
def interp(points):
 G=[];prod=[1]
 for x,y in points:
  c=(y-sum(k*pow(x,j,P) for j,k in enumerate(G)))*pow(sum(k*pow(x,j,P) for j,k in enumerate(prod))%P,-1,P)%P
  G=[(a+c*b)%P for a,b in zip(G+[0],prod)]
  prod=[(a-x*b)%P for a,b in zip([0]+prod,prod+[0])]
 return G
degree=h+Max-1-r
rows=[row(b) for b in range(1,degree+6)]
cs=[interp([(i+1,rr[k]) for i,rr in enumerate(rows[:degree+1])]) for k in range(Max+1)]
assert all(all(sum(c*pow(i+1,j,P) for j,c in enumerate(cc))%P==rr[k] for k,cc in enumerate(cs)) for i,rr in enumerate(rows[degree+1:],degree+1))
z=[sum(c[n]*M for c,M in zip(cs,Mom))%P for n in range(degree+1)]
nu=S.Rational(2*(h+Max)+3,2)
def bet(n):
 return mm(S.factorial(n)/S.prod(nu-n-1+j for j in range(n+1)))
F=sum(x*pow(a0,n-h-Max,P)*pow(d0,-n-1,P)*bet(n) for n,x in enumerate(z))%P
assert F=={1000003:702196,1000033:310011}[P]
print("unrestricted original five axes, fixed actual x=y=z=w=1",P,len(minors),a0,d0,F, "polynomial coefficients",z)
