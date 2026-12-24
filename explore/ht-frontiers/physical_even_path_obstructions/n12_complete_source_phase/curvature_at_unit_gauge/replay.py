import json,sys,hashlib
from pathlib import Path
from fractions import Fraction as F
from math import comb,factorial
from itertools import product
raw=Path(sys.argv[1]).read_bytes();print('coefficient input SHA',hashlib.sha256(raw).hexdigest())
C=[tuple(map(F,v)) for v in json.loads(raw)['coefficients']]
def add(*X):return tuple(sum(x[j] for x in X) for j in (0,1))
def times(X,c):return tuple(sorted(v*c for v in X))
def mul(A,B):
 x=[a*b for a,b in product(A,B)];return min(x),max(x)
def div(A,B):assert B[0]*B[1]>0;return mul(A,(1/B[1],1/B[0]))
def sg(A):return 1 if A[0]>0 else -1 if A[1]<0 else 0
M=[F(1)]+[F(0)]*7
for _ in range(4):M=[sum(M[j]*F(comb(k,j),k-j+1) for j in range(k+1)) for k in range(8)]
M=[v/2**k for k,v in enumerate(M)]
M=[sum(comb(k,j)*(-1)**(k-j)*M[j] for j in range(k+1)) for k in range(8)]
assert M[:3]==[1,0,F(1,12)]
def bern_weight(n,i,k,a,b):
 return sum(F(comb(k,h)*comb(i,h),comb(n,h))*a**(k-h)*(b-a)**h for h in range(min(i,k)+1))
def derivative(a,b,l,u):
 n=7-a-b
 z=[]
 for i in range(n+1):
  cs=[]
  for j in range(a+b,8):
   f=sum(comb(j,e)*F(factorial(e),factorial(e-a))*F(factorial(j-e),factorial(j-e-b))*M[j-e]*bern_weight(n,i,e-a,l,u) for e in range(a,j-b+1))
   cs.append(times(C[j],f))
  z.append(add(*cs))
 return min(t[0] for t in z),max(t[1] for t in z)
l,u=F(2),F(13)
assert sg(derivative(0,0,l,l))==1 and sg(derivative(0,0,u,u))==-1
a,b=l,u
for _ in range(28):
 m=(a+b)/2
 if sg(derivative(0,0,m,m))==1:a=m
 else:b=m
l=a;a,b=l,u
for _ in range(28):
 m=(a+b)/2
 if sg(derivative(0,0,m,m))==-1:b=m
 else:a=m
u=b
assert l<u and sg(derivative(0,0,l,l))==1 and sg(derivative(0,0,u,u))==-1
Aw,Ay,Aww,Awy,Ayy=[derivative(a,b,l,u) for a,b in [(1,0),(0,1),(2,0),(1,1),(0,2)]]
W=times(div(Ay,Aw),-1)
second=times(div(add(Ayy,times(mul(Awy,W),2),mul(Aww,mul(W,W))),Aw),-1)
curv=times(add(second,times(W,2),(F(-2),F(-2))),2)
out={'z_centered':(l,u),'Aw':Aw,'Ay':Ay,'Aww':Aww,'Awy':Awy,'Ayy':Ayy,'dz_dy':W,'d2z_dy2':second,'d2xi_dg2':curv}
for label,(a,b) in out.items():print(label,float(a),float(b))
Path('receipt.json').write_text(json.dumps({key:list(map(str,val)) for key,val in out.items()},indent=2)+'\n')
