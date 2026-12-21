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
def row(b,Mat=A0,aa0=a0,dd0=d0):
 aa=Mat+b*Ce*Ce.T; AA=aa.inv();DD=mm(aa.det())
 assert DD==(aa0+dd0*b)%P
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
nu=S.Rational(2*(h+Max)+3,2)
def bet(n):
 return mm(S.factorial(n)/S.prod(nu-n-1+j for j in range(n+1)))
ex=E.index((0,8)); ey=E.index((1,2));U=Co[:,ex];V=Co[:,ey]
Mbase=A0-1000*U*U.T
def affine(M1):
 aa=M1.det();dd=(M1+Ce*Ce.T).det()-aa
 return aa,dd
A00,D00=affine(Mbase);A11,D11=affine(A0)
aa0,aa1,dd0,dd1=map(mm,[A00,A11-A00,D00,D11-D00])
assert aa1*dd1%P
xstar=-dd0*pow(dd1,-1,P)%P
astar=(aa0+aa1*xstar)%P
assert astar
ell=(U.T*Mbase.inv()*Ce)[0]*A00
assert (A11-A00)*D00-A00*(D11-D00)==1000*ell**2 and ell
M2=Mbase+1000*V*V.T
a02,d02=affine(M2);a12,d12=affine(M2+1000*U*U.T)
ell2=(U.T*M2.inv()*Ce)[0]*a02
assert (a12-a02)*d02-a02*(d12-d02)==1000*ell2**2
shape1=1000*ell**2/(A00*(D11-D00))
shape2=1000*ell2**2/(a02*(d12-d02))
assert shape1>0 and shape2>0 and shape1!=shape2
XX=[]
for x in range(1,16):
 mat=Mbase+1000*x*U*U.T
 am,dm=(aa0+aa1*x)%P,(dd0+dd1*x)%P
 bs=[b for b in range(1,degree+5) if (am+dm*b)%P]
 vals=[(b, sum(t*M for t,M in zip(row(b,mat,am,dm),Mom))%P) for b in bs]
 z=interp(vals[:degree+1])
 assert all(sum(c*pow(b,j,P) for j,c in enumerate(z))%P==vv for b,vv in vals[degree+1:])
 XX.append(z)
print("letter shapes",shape1,shape2,"approx",float(shape1),float(shape2))
Cs=[interp([(i+1,xx[n]) for i,xx in enumerate(XX[:13])]) for n in range(degree+1)]
assert all(all(sum(c*pow(i+1,j,P) for j,c in enumerate(pp))%P==xx[n] for n,pp in enumerate(Cs)) for i,xx in enumerate(XX[13:],13))
res=0
for n,pp in enumerate(Cs):
 eps=[sum(a*comb(j,k)*pow(xstar,j-k,P) for j,a in enumerate(pp) if j>=k)%P for k in range(n+1)]
 ell=sum(eps[k]*mm(S.binomial(n+1-nu,n-k))*pow(aa1*pow(astar,-1,P)%P,n-k,P) for k in range(n+1))%P
 res=(res+ell*pow(astar,n-h-Max,P)*pow(dd1,-n-1,P)*bet(n))%P
print("normalized residue sqrt(a(x*)) Res_(d=0) F(x)dx modulo",P,res)
assert res=={1000003:511407,1000033:926309}[P]
