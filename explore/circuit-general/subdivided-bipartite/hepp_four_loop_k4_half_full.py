"""Exact H=T=1 four-loop graph with a fractional K4 residual."""
from itertools import combinations
from math import prod,factorial
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
import sympy as S

E=((0,2),(0,3),(1,4),(1,5),(2,4),(2,5),(3,4),(3,5),(4,5))
V=range(6);n=4;N=len(E);scope=tuple(range(N))
powers=tuple(1<<(6*i) for i in scope)
B=S.Matrix([[int(v==a)-int(v==b) for a,b in E] for v in V if v])
lam=S.Matrix((1,1,0,-1,-2))
@lru_cache(None)
def small_det(matrix):
 b=[list(r) for r in matrix];sg=1;d=1
 for i in range(len(b)-1):
  j=next((j for j in range(i,len(b)) if b[j][i]),None)
  if j is None:return 0
  if i!=j:b[i],b[j]=b[j],b[i];sg=-sg
  q=b[i][i]
  for j in range(i+1,len(b)):
   for k in range(i+1,len(b)):b[j][k]=(q*b[j][k]-b[j][i]*b[i][k])//d
   b[j][i]=0
  d=q
 return sg*b[-1][-1]
def complement(T):return tuple(k for k in scope if k not in T)
def det_matrix(M):return small_det(tuple(tuple(int(a) for a in row) for row in M.tolist()))
trees={}
for T in combinations(scope,5):
 if det_matrix(B[:,T]):
  vs=B[:,T].inv()*lam
  assert all(v.q==1 for v in vs)
  trees[T]=[int(v) for v in vs]
T=next(iter(trees))
Q0=B[:,T].inv()
CC=[]
for e in complement(T):
 co=[0]*N;co[e]=1
 for j,v in zip(T,-Q0*B[:,e]):co[j]=int(v)
 CC.append(co)
C=S.Matrix(CC)
def Cdet(T):return det_matrix(C[:,T])
Y=[{} for e in scope]
for T,I in trees.items():
 mask=sum(powers[i] for i in complement(T))
 for t,v in zip(T,I):
  if v:Y[t][mask]=v
print('tree counts; signed current supports',len(trees),[len(y) for y in Y],flush=True)
Nf={}
for e,f in combinations(scope,2):
 p={}
 for K in combinations(complement((e,f)),3):
  w=Cdet((*K,e))*Cdet((*K,f))
  if w:p[sum(powers[i] for i in K)]=w
 Nf[e,f]=p
def mult(a,b):
 c={}
 for i,x in a.items():
  for j,y in b.items():
   k=i+j;c[k]=c.get(k,0)+x*y
 return {k:v for k,v in c.items() if v}
def app(a,b,s=1):
 for k,w in b.items():a[k]=a.get(k,0)+s*w
def haf(A):
 a,b,c,d=A
 H=mult(Nf[a,b],Nf[c,d])
 app(H,mult(Nf[a,c],Nf[b,d]))
 app(H,mult(Nf[a,d],Nf[b,c]))
 return {k:v for k,v in H.items() if v}
P={}
for A in combinations(range(1,N),4):
 T=tuple(i for i in range(1,N) if i not in A)
 D=Cdet(A)*Cdet(T)
 if not D:continue
 sign=(-1)**sum(a>t for a in A for t in T)
 f=haf(A)
 if not f:continue
 for e in sorted(T,key=lambda e:len(Y[e])): f=mult(f,Y[e])
 app(P,f,sign*D)
P={k:v for k,v in P.items() if v}
print('nonzero combined numerator monomials',len(P),flush=True)

# Independent raw point verification via original grounded inverse and cycle matrix.
zs=list(map(S.Rational,(1,2,3,5,7,11,13,17,19)))
U=(C*S.diag(*zs)*C.T).det()
W=S.diag(*[1/z for z in zs]);Lg=(B*W*B.T).inv()
y=W*B.T*Lg*lam
cov=W*B.T*Lg*B*W/2
Pv=0
for A in combinations(range(1,N),4):
 T=tuple(i for i in range(1,N) if i not in A)
 D=Cdet(A)*Cdet(T)
 if not D:continue
 sign=(-1)**sum(a>t for a in A for t in T)
 a,b,c,d=A
 Pv+=D*sign*(cov[a,b]*cov[c,d]+cov[a,c]*cov[b,d]+cov[a,d]*cov[b,c])*prod(y[i] for i in T)
def unpack(k):return tuple((k>>(6*i))&63 for i in scope)
assert sum(S.Integer(v)*prod(t**a for t,a in zip(zs,unpack(k))) for k,v in P.items())==4*Pv*U**6
print("exact original raw density compared against independent grounded covariance",flush=True)


from itertools import permutations
import odd_three_point as otp
@lru_cache(None)
def gam(a):
 assert a>0
 return Q(factorial(a//2-1)) if a%2==0 else Q(factorial(a-1),4**((a-1)//2)*factorial((a-1)//2))
@lru_cache(None)
def beta(a,b):return gam(a)*gam(b)/gam(a+b)
EE=((0,1),(0,2),(0,3),(1,2),(2,3),(1,3))
actions=[tuple(EE.index(tuple(sorted((p[a],p[b])))) for a,b in EE) for p in permutations(range(4))]
G=Counter()
for p,c in P.items():
 u=unpack(p);a=[2*(z+1) for z in u];a[0]=60-sum(a[1:])
 y0=a[0]+a[1];y1=a[2]+a[3];w=a[8]
 be=(15-y1,15-w);assert min(be)>0
 kw=(y0,a[4],a[5],a[6],y1+w-15,a[7])
 k=min(tuple(kw[i] for i in pp) for pp in actions)
 G[k]+=Q(c,4)*beta(a[0],a[1])*beta(a[2],a[3])*beta(*be)
V=[Q(0),Q(0)]
terms=0
for k,c in G.items():
 if not c:continue
 terms+=1
 a=tuple(Q(z,2) for z in k)
 y=otp.tetrahedron(a[:3],a[3:],Q(15,2))
 for i,z in enumerate(y):V[i]+=c*z
assert V==[Q(4,105),Q(-1,420)] and terms==572
print("exact four-loop near K4 amplitude of pi^2/pi^4",V,"scalar classes",terms,flush=True)
