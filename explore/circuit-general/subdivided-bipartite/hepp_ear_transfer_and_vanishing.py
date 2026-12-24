"""Exact triangle-with-three-ears transfer and all-current-word Stokes identity."""
import sympy as S
from itertools import combinations
from math import prod
from random import Random

E=((0,1),(1,2),(2,0),(0,3),(3,1),(1,4),(4,2),(2,5),(5,0))
B=S.Matrix([[int(v==a)-int(v==b) for a,b in E] for v in range(1,6)])
C=S.Matrix([[1,1,1,0,0,0,0,0,0],[-1,0,0,1,1,0,0,0,0],
            [0,-1,0,0,0,1,1,0,0],[0,0,-1,0,0,0,0,1,1]])
assert C*B.T==S.zeros(4,5)
u,v,w=S.symbols("u v w",positive=True)
xx=(u,v,w);total=sum(xx)
K=S.Matrix(3,3,lambda i,j:(xx[i]*int(i==j)-xx[i]*xx[j]/total)/2)
def wick_j(j):
 return S.factor(sum(K[j,i]*K[(i+1)%3,(i+2)%3] for i in range(3))/xx[j])
for j in range(3):
 expect=prod(xx[i] for i in range(3) if i!=j)*(3*xx[j]-total)/(4*total**2)
 assert S.factor(wick_j(j)-expect)==0
coeff=[S.simplify(wick_j(j).subs(w,1-u-v)/S.sqrt(u*v*(1-u-v))) for j in range(3)]
root=S.sqrt(u*v*(1-u-v))
assert S.simplify(coeff[0]-coeff[2]+root.diff(u)/2)==0
assert S.simplify(coeff[1]-coeff[2]+root.diff(v)/2)==0
print("exact post-transfer real core one-form is -d sqrt(x0*x1*x2)/2",flush=True)

q=S.symbols("q0:3");r=S.symbols("r0:3")
x=(u,v,1-u-v);vars=(u,v,*q,*r)
tau=tuple(x[i]/q[i] for i in range(3))+tuple(f for i in range(3) for f in (x[i]*r[i]/(1-q[i]),x[i]*(1-r[i])/(1-q[i])))
J=S.Matrix(tau).jacobian(vars)
BB=S.Matrix([[int(v==a)-int(v==b) for a,b in E[:3]] for v in (1,2)])
pairs=list(combinations(range(8),2))
pieces=(((0,1),(2,3),1),((0,2),(1,3),-1),((0,3),(1,2),1))
def sign(seq):return (-1)**sum(seq[i]>seq[j] for i in range(len(seq)) for j in range(i+1,len(seq)))
def eval_original(par,lam):
 T=S.diag(*[t.subs(par) for t in tau]);D=J.subs(par)
 M=C*T*C.T; U=M.det()
 xnum=[z.subs(par) for z in x]
 qnum=[z.subs(par) for z in q]
 snum=[xnum[i]/(1-qnum[i]) for i in range(3)]
 assert U==prod(T[i,i]+snum[i] for i in range(3))
 W=T.inv(); y=W*B.T*(B*W*B.T).inv()*lam
 HA=C*S.diag(*y)*D
 y_eff=[y[i]/qnum[i] for i in range(3)]
 eff=[-sum(lam),*lam[:2]]
 for i,(a,b) in enumerate(E[:3]):
  ri=r[i].subs(par);delta=lam[2+i]
  eff[a]+=(1-ri)*delta;eff[b]+=ri*delta
 assert BB*S.Matrix(y_eff)==S.Matrix(eff[1:])
 # All three raw source-to-current identities, independently checked by grounded solve.
 for i in range(3):
  ri=r[i].subs(par);z=lam[2+i];other=(1-qnum[i])*y_eff[i]
  assert y[3+2*i]==other-(1-ri)*z
  assert y[4+2*i]==other+ri*z
 dM=[C*S.diag(*list(D[:,j]))*C.T for j in range(8)]
 Gi=[m*M.inv() for m in dM]
 Q={(a,b):-(Gi[a]*dM[b]-Gi[b]*dM[a])/2 for a,b in pairs}
 vals={}
 for p1,p2,sp in pieces:
  for A in pairs:
   for B0 in pairs:
    L=(*A,*B0)
    if len(set(L))!=4:continue
    h=tuple(sorted(L))
    vals[h]=vals.get(h,0)+sp*sign(L)*Q[A][p1]*Q[B0][p2]
 res=0
 for A,z in vals.items():
  H=tuple(i for i in range(8) if i not in A)
  res+=sign((*A,*H))*z*HA[:,H].det()
 f=[prod(xnum[i] for i in range(3) if i!=j)*(3*xnum[j]-1)/4 for j in range(3)]
 real_hol=(f[0]-f[2])*(y_eff[1]-y_eff[2])-(f[1]-f[2])*(y_eff[0]-y_eff[2])
 expect=real_hol*prod(snum[i]*lam[2+i]/(qnum[i]*(1-qnum[i])) for i in range(3))
 return res,expect
rng=Random(11703);nonzero=0
for z in range(10):
 a=S.Rational(rng.randrange(1,5),12);b=S.Rational(rng.randrange(1,5),12)
 par=dict(zip(vars,(a,b,*[S.Rational(rng.randrange(1,8),8) for i in range(6)])))
 l=S.Matrix([rng.choice((-4,-3,-2,1,2,3)) for i in range(5)])
 A,D=eval_original(par,l)
 assert A==D,(A,D,par,l)
 nonzero+=int(A!=0)
assert nonzero
print("10 signed exact original raw Pfaffian/holomorphic density checks; nonzero raw points =",nonzero)

G0=tuple((i,j) for i in range(3) for j in range(3,7) if (i,j)!=(0,3))
def tight_sets(E,n):
 ans=[]
 for m in range(1<<n):
  k=m.bit_count()
  if k<2:continue
  T=tuple(i for i,(a,b) in enumerate(E) if (m>>a&1) and (m>>b&1))
  assert len(T)<=2*k-3
  if len(T)==2*k-3:ans.append((T,k-2))
 return ans
from collections import Counter
TS=tight_sets(G0,7)
assert Counter(l for S,l in TS)=={0:11,4:1,5:1}
assert not any(l%2 and len(S)<len(G0) for S,l in TS)
G=G0+tuple(e for i,(a,b) in enumerate(G0) for e in ((a,7+i),(7+i,b)))
assert len(G)==33 and len(G)-(7+len(G0))+1==16
assert len(G0)-7+1==5 and all((i,j) in G0 for i in range(3) for j in (4,5,6))
print("non-SP core tight loop ranks:",dict(sorted(Counter(l for S,l in TS).items())),"fully eared graph loops:16")
