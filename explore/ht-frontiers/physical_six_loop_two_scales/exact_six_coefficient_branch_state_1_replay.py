import sympy as s
from collections import defaultdict
from functools import lru_cache
u,v=s.symbols('u v')
T=((1,2,3),(2,3,5)); lam=(2,-1); phi=(2,-1,3); j=s.Matrix([1,-2])
z=lambda t:s.Matrix([[t[0]+t[2],t[2]],[t[2],t[1]+t[2]]])
Z0,Z1=map(z,T); L=Z0+Z1; Sig=L.inv(); mu=Sig*Z1*j
J=((u,v,-u-v),(j[0]-u,j[1]-v,-j[0]-j[1]+u+v))
y=[]
for ts,w in zip(T,lam):
 c=[s.Rational(1,t) for t in ts]; leaf=(w+sum(a*b for a,b in zip(c,phi)))/sum(c)
 y.append(tuple(a*(b-leaf) for a,b in zip(c,phi)))
 assert sum(y[-1])==-w
def wedge(A,B):
 out=defaultdict(lambda:0)
 for i,a in A.items():
  for j,b in B.items():
   if i&j:continue
   parity=sum((j&((1<<k)-1)).bit_count() for k in range(8) if i>>k&1)%2
   out[i|j]+=(-1)**parity*a*b
 return {i:s.expand(a) for i,a in out.items() if a!=0}
D={0:1}; W={0:1}
for ell in range(2):
 ext=[]; h={}
 for i in range(3):
  Ji,yi=J[ell][i],y[ell][i]
  a={1<<(2*i):-yi,1<<(2*i+1):Ji} if i<2 else {}
  ext.append(a)
  D=wedge(D,{**a,1<<(4+2*ell):yi,1<<(5+2*ell):-Ji})
 for i,a in enumerate(ext):
  k,m=[q for q in range(3) if q!=i]
  Delta=(-1)**i*(J[ell][k]*y[ell][m]-y[ell][k]*J[ell][m])
  for bit,t in a.items():h[bit]=h.get(bit,0)+Delta*t
 W=wedge(W,h)
 assert all(s.expand(sum(((-1)**i*(J[ell][k]*y[ell][m]-y[ell][k]*J[ell][m]))*a[i] for i,(k,m) in enumerate([(1,2),(0,2),(0,1)])))==0 for a in (J[ell],y[ell]))
direct={k^240:v for k,v in D.items() if k&240==240}
assert all(s.expand(direct.get(k,0)-W.get(k,0))==0 for k in direct.keys()|W.keys())
@lru_cache(None)
def mom(A):
 if not sum(A):return 1
 i=next(i for i,k in enumerate(A) if k); B=list(A); B[i]-=1
 out=mu[i]*mom(tuple(B))
 for j,k in enumerate(B):
  if k:
   C=B.copy(); C[j]-=1
   out+=k*Sig[i,j]*mom(tuple(C))
 return out
expect=lambda expr:sum(c*mom(A) for A,c in s.Poly(expr,u,v).terms())
out=[(k,expect(W[k])) for k in sorted(W)]
print(y,L.det(),list(mu),out)
w=dict(out)
pf=w[3]*w[12]-w[5]*w[10]+w[9]*w[6]
print('Pfaffian',pf)
assert pf!=0
