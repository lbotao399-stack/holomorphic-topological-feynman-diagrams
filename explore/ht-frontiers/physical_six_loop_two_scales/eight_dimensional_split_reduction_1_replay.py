import sympy as s
from functools import lru_cache
from collections import defaultdict
x,y,u,v=s.symbols('x y u v')
Q=s.Rational
ports=((1,6,4),(1,6,3)); leaves=((0,7),(2,5)); source=list(map(Q,[2,2,1,'1001/1000','-1001/1000',-2,-2,-1]))
E=[(0,1),(1,2),(2,3),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),(4,7),(3,4)]
def wick(variables,z,mu):
 cov=z.inv()
 @lru_cache(None)
 def m(A):
  if not sum(A):return 1
  i=next(i for i,k in enumerate(A) if k);B=list(A);B[i]-=1
  out=mu[i]*m(tuple(B))
  for j,k in enumerate(B):
   if k:
    D=B.copy();D[j]-=1;out+=k*cov[i,j]*m(tuple(D))
  return s.expand(out)
 return lambda p:s.expand(sum(c*m(A) for A,c in s.Poly(p,*variables).terms()))
def wedge(A,B):
 out=defaultdict(lambda:0)
 for i,a in A.items():
  for j,b in B.items():
   if not i&j:
    par=sum((j&((1<<k)-1)).bit_count() for k in range(6) if i>>k&1)%2
    out[i|j]+=(-1)**par*a*b
 return {i:s.expand(a) for i,a in out.items() if a!=0}
def xieta(p,k):return 1<<(2*(1,3,4).index(p)+k)
def run(T):
 time=dict(zip(E,T)); tb=time[3,4]; Zdiff=s.zeros(7)
 for (p,q),t in time.items():
  for a,b,c in [(p,p,1),(q,q,1),(p,q,-1),(q,p,-1)]:
   if a!=6 and b!=6:
    aa=a-int(a>6);bb=b-int(b>6);Zdiff[aa,bb]+=c/t
 lam=s.Matrix([c for i,c in enumerate(source) if i!=6]); phi0=Zdiff.inv()*lam
 phi=[0 if i==6 else phi0[i-int(i>6)] for i in range(8)]
 Zouter=s.ones(2)*tb; dets=1; out=[]
 for side,(P,V) in enumerate(zip(ports,leaves)):
  branch=s.Matrix([x,y])*(-1)**side; data=[]
  for leaf in V:
   t=[time[tuple(sorted((p,leaf)))] for p in P]
   yy=[(phi[p]-phi[leaf])/te for p,te in zip(P,t)]
   data.append((s.Matrix([[t[0]+t[2],t[2]],[t[2],t[1]+t[2]]]),yy))
  Z0,Z1=[A for A,_ in data]; L=Z0+Z1; dets*=L.det();mu=L.inv()*Z1*branch
  Zouter+=Z1-Z1*L.inv()*Z1
  J=((u,v,-u-v),(branch[0]-u,branch[1]-v,-sum(branch)+u+v))
  rr=[]
  for ell,(_,yc) in enumerate(data):
   R={}
   for i,p in enumerate(P):
    if p==6:continue
    j,k=[j for j in range(3) if j!=i]
    Delta=(-1)**i*(J[ell][j]*yc[k]-yc[j]*J[ell][k])
    R[xieta(p,0)]=-yc[i]*Delta;R[xieta(p,1)]=J[ell][i]*Delta
   rr.append(R)
  f=wick((u,v),L,mu);out.append({i:f(p) for i,p in wedge(*rr).items()})
 S={};a={xieta(3,0):1,xieta(4,0):-1};b={xieta(3,1):-1,xieta(4,1):1}
 M=wedge(wedge(*out),wedge(a,b))
 result=wick((x,y),Zouter,[0,0])(M[63]); U=Zouter.det()*dets
 assert U==Zdiff.det()*s.prod(T)
 return U,result
print(run([Q(1)]*13))

def cycle(T):
 from htk.graph import Graph
 from itertools import combinations
 C=s.Matrix(Graph(8,E).cycle_matrix()); M=C*s.diag(*T)*C.T; U=M.det(); H=C.T*M.inv()*C
 v=s.Matrix([int(e in {(0,4),(1,5),(3,5),(0,6),(2,6),(1,7)}) if e!=(3,4) else Q(1,1000) for e in E])
 d=v-H*s.diag(*T)*v
 @lru_cache(None)
 def haf(I):
  if not I:return 1
  a,*J=I;return sum(H[a,b]*haf(tuple(J[:j]+J[j+1:])) for j,b in enumerate(J))
 out=0
 for I in combinations(range(12),6):
  J=tuple(j for j in range(12) if j not in I); q=C[:,I].det()*C[:,J].det()
  if q:out+=(-1)**sum(i>j for i in I for j in J)*q*haf(I)*s.prod(d[i] for i in J)
 return U,out
fixtures=[[Q(1)]*13,list(map(Q,[2,3,5,7,11,13,17,19,23,29,31,37,41]))]
for T in fixtures:
 a=run(T);b=cycle(T)
 assert a==b
 print("transfer versus full cycle",a)
