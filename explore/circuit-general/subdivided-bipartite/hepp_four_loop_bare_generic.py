from itertools import combinations,permutations,product
from math import prod,factorial
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
import sympy as S
import odd_three_point as otp
import sys,json


CASES=[
((0,1),(0,2),(0,3),(1,2),(1,4),(2,5),(3,4),(3,5),(4,5)),
((0,1),(0,2),(0,3),(1,4),(1,5),(2,4),(2,5),(3,4),(3,5)),
((0,1),(0,2),(1,3),(1,5),(2,4),(2,5),(3,4),(3,5),(4,5)),
((0,1),(0,5),(1,2),(1,3),(2,4),(2,5),(3,4),(3,5),(4,5)),
((0,1),(0,5),(1,2),(1,5),(2,3),(2,4),(3,4),(3,5),(4,5)),
((0,2),(0,3),(1,4),(1,5),(2,4),(2,5),(3,4),(3,5),(4,5)),
((0,2),(0,4),(1,3),(1,5),(2,4),(2,5),(3,4),(3,5),(4,5)),
((0,2),(0,5),(1,3),(1,5),(2,4),(2,5),(3,4),(3,5),(4,5)),
((0,2),(0,4),(1,4),(1,5),(2,3),(2,5),(3,4),(3,5),(4,5)),
((0,3),(0,4),(1,3),(1,5),(2,4),(2,5),(3,4),(3,5),(4,5)),
((0,3),(0,5),(1,4),(1,5),(2,4),(2,5),(3,4),(3,5),(4,5)),
((0,4),(0,5),(1,4),(1,5),(2,3),(2,4),(2,5),(3,4),(3,5)),
((0,4),(0,5),(1,4),(1,5),(2,4),(2,5),(3,4),(3,5),(4,5))]
idx=int(sys.argv[1]) if len(sys.argv)>1 else 3
E=CASES[idx-1]
q=Q(15,2)
V=range(6);n=4;N=len(E);scope=tuple(range(N))
powers=tuple(1<<(6*i) for i in scope)
B=S.Matrix([[int(v==a)-int(v==b) for a,b in E] for v in V if v])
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
  trees[T]=B[:,T].inv()
T=next(iter(trees))
Q0=B[:,T].inv()
CC=[]
for e in complement(T):
 co=[0]*N;co[e]=1
 for j,v in zip(T,-Q0*B[:,e]):co[j]=int(v)
 CC.append(co)
C=S.Matrix(CC)
def Cdet(T):return det_matrix(C[:,T])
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
def reduction():
 st=[(min(a,b),max(a,b),i,0) for i,(a,b) in enumerate(E)]
 rec=[]
 while len(st)>1:
  pairs=tuple(combinations(st,2))
  par=next(((a,b) for a,b in pairs if a[:2]==b[:2]),None)
  if par:
   a,b=par;k=0;u,v=a[:2]
  else:
   deg=Counter(v for e in st for v in e[:2])
   good=next((v for v,c in deg.items() if c==2),None)
   if good is None:break
   a,b=[e for e in st if good in e[:2]]
   u,v=sorted((set(a[:2])|set(b[:2]))-{good});k=1
  rank=a[3]+b[3]+(k==0)
  rec.append((k,a[2],b[2],int((a[3]+k)%2==0 and (b[3]+k)%2==0),rank))
  st.remove(a);st.remove(b);st.append((u,v,N+len(rec)-1,rank))
 return rec,st

RR,SC=reduction();Pipower=sum(e[3] for e in RR)
print('scope',idx,'edges',E,'core',SC,'Pi power',Pipower,flush=True)
@lru_cache(None)
def gam(a):
 assert a>0,(a,)
 return Q(factorial(a//2-1)) if a%2==0 else Q(factorial(a-1),4**((a-1)//2)*factorial((a-1)//2))
@lru_cache(None)
def beta(a,b):return gam(a)*gam(b)/gam(a+b)
RW=[]
for A in combinations(range(1,N),4):
 T=tuple(i for i in range(1,N) if i not in A)
 D=Cdet(A)*Cdet(T)
 if not D:continue
 H=haf(A)
 if H:RW.append((T,H,D*(-1)**sum(a>t for a in A for t in T)))
def unpack(k):return tuple((k>>(6*i))&63 for i in scope)
if len(SC)==1:
 typ='SP'
 looms=0
else:
 SV=sorted({v for a,b,i,n in SC for v in (a,b)})
 SS={tuple(sorted((a,b))):i for a,b,i,n in SC}
 looms=len(SC)-len(SV)+1
 if looms==3:
  typ='K4'
  TT=((0,1),(0,2),(0,3),(1,2),(2,3),(1,3))
  choices=[]
  for p in permutations(SV):
   pp=tuple(SS[tuple(sorted((p[a],p[b])))] for a,b in TT)
   choices.append(pp)
 elif looms==4 and len(SV)==5:
  typ='W4'
  order=otp.terminal_order([e[:2] for e in SC])
  core_rows,direct=order
  asidx=[s[2] for s in SC]
  choices=None
 else:
  raise ValueError(SC)
@lru_cache(None)
def reduce_scalar(packed):
 a=[2*(u+1) for u in unpack(packed)];a[0]=15*n-sum(a[1:])
 z=Q(1,4);mn=9999
 for k,i,j,power,rank in RR:
  x,y=a[i],a[j]
  if k:ax,ay=x,y;s=x+y
  else:ax,ay=15-y,15-x;s=x+y-15
  mn=min(mn,ax,ay);assert ax>0 and ay>0
  z*=beta(ax,ay);a.append(s)
 if typ=='SP':
  assert a[-1]==0
  return (),z,mn
 if typ=='K4':
  k=min(tuple(a[i] for i in order) for order in choices)
  return k,z,mn
 from itertools import combinations
 pairs=tuple(combinations(range(3),2))
 key=min((tuple(a[asidx[direct[pairs.index(tuple(sorted((w[i],w[j]))))]]]
                             if direct[pairs.index(tuple(sorted((w[i],w[j]))))] is not None else 0 for i,j in pairs),
          tuple(sorted(tuple(a[asidx[row[j]]] for j in w) for row in core_rows))) for w in permutations(range(3)))
 return key,z,mn
@lru_cache(None)
def master(k):
 if typ=='SP':return (Q(1),)
 if typ=='K4':
  a=tuple(Q(v,2) for v in k)
  return otp.tetrahedron(a[:3],a[3:],q)
 d,st=k
 assert not any(v%2 for v in d) and not any(v%2 for an in st for v in an)
 return otp.three_terminal(tuple(tuple(v//2 for v in an) for an in st),tuple(v//2 for v in d),q)

def evaluation(L,check=False):
 assert len(L)==6 and not sum(L)
 LB=S.Matrix(L[1:])
 scale=S.ilcm(*(v.q for v in LB))
 lb=[int(v*scale) for v in LB]
 Y=[{} for e in scope]
 for T,mat in trees.items():
  mask=sum(powers[i] for i in complement(T))
  for t,row in zip(T,mat.tolist()):
   z=sum(int(a)*b for a,b in zip(row,lb))
   if z:Y[t][mask]=z
 P={}
 for T,H,D in RW:
  V=H
  for e in sorted(T,key=lambda e:len(Y[e])):V=mult(V,Y[e])
  app(P,V,D)
 P={p:v for p,v in P.items() if v}
 mn=999999
 M=Counter()
 for z,c in P.items():
  k,f,m=reduce_scalar(z); mn=min(mn,m)
  M[k]+=c*f
 value=[Q(0)]*(1 if typ=='SP' else 2)
 for k,v in M.items():
  if v:
   for j,u in enumerate(master(k)):value[j]+=v*u
 if check:
  ts=list(map(S.Rational,(1,2,3,5,7,11,13,17,19)))
  U=(C*S.diag(*ts)*C.T).det()
  W=S.diag(*[1/t for t in ts]);Lg=(B*W*B.T).inv()
  y=W*B.T*Lg*S.Matrix(lb)
  cov=W*B.T*Lg*B*W/2
  expect=0
  for A in combinations(range(1,N),4):
   T=tuple(i for i in range(1,N) if i not in A)
   D=Cdet(A)*Cdet(T)*(-1)**sum(a>t for a in A for t in T)
   a,b,c,d=A
   expect+=D*(cov[a,b]*cov[c,d]+cov[a,c]*cov[b,d]+cov[a,d]*cov[b,c])*prod(y[i] for i in T)
  assert sum(S.Integer(v)*prod(t**e for t,e in zip(ts,unpack(k))) for k,v in P.items())==4*expect*U**6
 value=[v/int(scale)**4 for v in value]
 print('exact generic bare case',idx,'sources',L,'monomials',len(P),'core terms',sum(bool(v) for v in M.values()),'min beta',mn,'val',value,flush=True)
 return value

GS=[]
idxE={frozenset(e):i for i,e in enumerate(E)}
for p in permutations(V):
 try: pp=[idxE[frozenset(p[v] for v in E[i])] for i in scope]
 except KeyError:continue
 s=(-1)**sum(pp[i]>pp[j] for i in scope for j in range(i+1,len(E)))
 GS.append((p,s))
d2=tuple(v for v in V if sum(v in e for e in E)==2)
rd=4-len(d2)
seeds=[z for z in product(range(rd+1),repeat=5) if sum(z)==rd]
def trace(p):
 rem=set(V);W=[1]+[0]*rd
 while rem:
  a=b=min(rem);k=0
  while b in rem:rem.remove(b);b=p[b];k+=1
  assert b==a
  for i in range(k,rd+1):W[i]+=W[i-k]
 return W[-1]-(W[-2] if rd else 0)
zdim=sum(s*trace(p) for p,s in GS)
assert zdim%len(GS)==0
dim=zdim//len(GS)
print('invariants',dim,'automorphisms',len(GS),'bivalent factors',d2,flush=True)
def projection(L):
 return tuple(sum(a*prod(L[p[i+1]]**z[i] for i in range(5)) for p,a in GS) for z in seeds)
from random import Random
rng=Random(8171+idx)
rows=[];vals=[];points=[]
while len(rows)<dim:
 l=tuple(rng.choice((-2,-1,0,0,1,2)) for j in range(5))
 L=(-sum(l),*l);fact=prod(L[v] for v in d2)
 if not fact:continue
 rr=projection(L)
 if S.Matrix(rows+[rr]).rank()<=len(rows):continue
 points.append(L);rows.append(rr)
 vals.append([S.Rational(v/fact) for v in evaluation(L,len(rows)==1)])
rows=S.Matrix(rows);cols=rows.rref()[1]
coef=rows[:,cols].inv()*S.Matrix(vals)
print('COMPLETE',idx,'prefix',Pipower,'type',typ,'seeds', [seeds[j] for j in cols],'coefficients',list(map(list,coef.tolist())),flush=True)
tested=0
while tested<1:
 l=tuple(Q(rng.randrange(-6,7),3) for j in range(5));L=(-sum(l),*l);fact=prod(L[v] for v in d2)
 if not fact or L in points:continue
 rr=projection(L)
 gv=list(S.Matrix(1,dim,[rr[j] for j in cols])*coef*fact)
 got=evaluation(L,True);assert gv==got,(gv,got,L)
 tested+=1
