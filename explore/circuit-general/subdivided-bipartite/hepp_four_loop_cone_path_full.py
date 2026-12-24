"""Exact T=1 four-loop cone-path completed scalar by termwise SP beta reduction."""
from itertools import combinations
from math import prod,factorial
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
import sympy as S

E=tuple((i,i+1) for i in range(4))+tuple((i,5) for i in range(5))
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
   assert good is not None
   a,b=[e for e in st if good in e[:2]]
   u,v=sorted((set(a[:2])|set(b[:2]))-{good});k=1
  rank=a[3]+b[3]+(k==0)
  rec.append((k,a[2],b[2],int((a[3]+k)%2==0 and (b[3]+k)%2==0),rank))
  st.remove(a);st.remove(b);st.append((u,v,N+len(rec)-1,rank))
 return rec
RR=reduction()
Pipower=sum(e[3] for e in RR)
print('series/parallel recipe',RR,'Pi power',Pipower,flush=True)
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
@lru_cache(None)
def integral(packed):
 a=[2*(u+1) for u in unpack(packed)];a[0]=15*n-sum(a[1:])
 z=Q(1,4);mn=9999
 for k,i,j,power,rank in RR:
  x,y=a[i],a[j]
  if k: ax,ay=x,y;s=x+y
  else: ax,ay=15-y,15-x;s=x+y-15
  mn=min(mn,ax,ay)
  assert ax>0 and ay>0,(unpack(packed),RR,ax,ay)
  z*=beta(ax,ay);a.append(s)
 assert a[-1]==0
 return z,mn
def evaluation(L,check=False):
 assert len(L)==5
 LB=S.Matrix((*L[1:],-sum(L)))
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
  F=H
  for e in sorted(T,key=lambda e:len(Y[e])):F=mult(F,Y[e])
  app(P,F,D)
 P={p:v for p,v in P.items() if v}
 value=Q(0);mn=9999
 for packed,c in P.items():
  w,md=integral(packed)
  value+=c*w;mn=min(mn,md)
 if check:
  ts=list(map(S.Rational,(1,2,3,5,7,11,13,17,19)))
  U=(C*S.diag(*ts)*C.T).det()
  W=S.diag(*[1/z for z in ts]);Lg=(B*W*B.T).inv()
  y=W*B.T*Lg*S.Matrix(lb)
  cov=W*B.T*Lg*B*W/2
  expect=0
  for A in combinations(range(1,N),4):
   T=tuple(i for i in range(1,N) if i not in A)
   D=Cdet(A)*Cdet(T)*(-1)**sum(a>t for a in A for t in T)
   a,b,c,d=A
   expect+=D*(cov[a,b]*cov[c,d]+cov[a,c]*cov[b,d]+cov[a,d]*cov[b,c])*prod(y[i] for i in T)
  assert sum(S.Integer(v)*prod(t**e for t,e in zip(ts,unpack(k))) for k,v in P.items())==4*expect*U**6
 print('exact termwise',L,'cycle numerator count',len(P),'min doubled beta',mn,'value/pi^2',value/(int(scale)**4),flush=True)
 return value/(int(scale)**4)
def basis(L):
 a,b,c,d,e=L;u=a+e;v=b+d;w=c;p=a-e;q=b-d
 return (u*u,v*v,w*w,u*v,u*w,v*w,p*p,p*q,q*q)
from random import Random
R=Random(84522);pts=[];rows=[];Y=[]
while len(pts)<9:
 L=tuple(R.randrange(-2,3) for j in range(5))
 if not L[0]*L[-1]:continue
 row=basis(L)
 if S.Matrix(rows+[row]).rank()<=len(rows):continue
 pts.append(L);rows.append(row)
 for_check=(len(pts)==1)
 Y.append(S.Rational(evaluation(L,for_check))/(L[0]*L[-1]))
coef=S.Matrix(rows).inv()*S.Matrix(Y)
assert list(coef)==[S.Rational(k,720) for k in (1,4,48,4,8,16,-1,-4,-4)]
print('quadratic coefficients in (u^2,v^2,w^2,uv,uw,vw,p^2,pq,q^2)',list(coef),flush=True)
for VV in [(1,2,0,-1,3),tuple(map(S.Rational,('-954/210','-639/210','129/210','-143/210','1607/210')))]:
 value=evaluation(VV,True)
 assert value==S.Rational(VV[0]*VV[-1])*sum(c*b for c,b in zip(coef,basis(VV)))
