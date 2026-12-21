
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
m=2
g0=S.Integer(1);xi0=S.Integer(1000);Xi=S.Rational(2001,2)
Delta=xi0-Xi
base=[1/xi0 if j==e else (S.Integer(1000) if j in I or j==16 else S.Integer(1)) for j in range(17)]+[1,1,1,1]
phi=S.Matrix([int(j in A) for j in range(11)])
j0=S.diag(*[1/S.Rational(x) for x in base])*B*phi
v=S.Rational(3,2);u=S.Rational(1,4)
b=1/(Xi+v/g0)
Co=C[:8,:17]
old=[j for j in range(17) if j!=16]
new=[18,20]
Ce=Co[:,e]
A0=Co*S.diag(*[base[j] if j!=e else 0 for j in range(17)])*Co.T
AA=A0+b*Ce*Ce.T
Ainv=AA.inv()
Jr=(Ce.T*Ainv*Ce)[0]
Y=[j0[j]-Delta*b*(Co[:,j].T*Ainv*Ce)[0] if j!=e else 1/b+Delta*(1-b*Jr) for j in range(17)]
KM={}
for i,j in combinations(old+new,2):
 if i<17 and j<17: z=(Co[:,i].T*Ainv*Co[:,j])[0]
 elif i==e: z=(1-b*Jr) # new d r column −e_i
 elif i<17: z=-b*(Co[:,i].T*Ainv*Ce)[0]
 else: z=-b*(1-b*Jr)
 KM[i,j]=z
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
def coeff(y,K):
 yy=list(map(mm,y))
 K={k:mm(z) for k,z in K.items()}
 @lru_cache(None)
 def haf(H):
  if not H:return 1
  i,*T=H
  return sum(K[i,j]*haf(tuple(T[:j0]+T[j0+1:])) for j0,j in enumerate(T))%P
 def prod(l):
  x=1
  for y in l:x=x*y%P
  return x
 return sum(s*prod(yy[j] for j in js)*haf(ms+tuple(new)) for js,ms,s in minors)%P
expected=coeff(Y,KM);assert expected
def trial(gm,q0):
 s=v/gm;r1=1/(s*u);r2=1/(s*(1-u))
 c=1/(Xi+s*(gm/g0-1))
 g1=q0*r1;g2=(v-q0)*r2
 T=base[:];T[e]=c;T[17:]=[g1,r1-g1,g2,r2-g2]
 assert all(t>0 for t in T)
 assert b==c/(1+c*s)
 M=C*S.diag(*T)*C.T
 Mi=M.inv()
 y=j0-C.T*Mi*C*S.diag(*T)*j0
 K=C.T*Mi*C
 a={18:1/r1,20:1/r2}
 assert y[17]+y[18]==1/g0 and y[19]+y[20]==1/g0
 assert all(y[j]==Y[j]*(b/c if j==e else 1) for j in range(17))
 assert all(K[i,j]==z*a.get(i,1)*a.get(j,1)*(b/c if e in (i,j) else 1) for (i,j),z in KM.items())
 assert M.det()==r1*r2*(1+c*s)*AA.det()
 actual=coeff(y,{k:K[k] for k in KM})
 assert actual==mm(b/(c*r1*r2))*expected%P
 return actual
q1=trial(S.Integer(2),S.Rational(3,4))
q2=trial(S.Integer(4),S.Rational(2,3))
assert q1!=q2
print("full positive fixed-source OFF-constraint signed sum",P,len(minors),expected,q1,q2)
