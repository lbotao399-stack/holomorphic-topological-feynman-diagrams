from sympy.polys.domains import ZZ_I as Z
from sympy.polys.rings import ring
from functools import lru_cache
from collections import defaultdict
import sys
R,t,x,y=ring('t x y',Z);i=Z(0,1);z=R.zero
rows=[tuple(map(int,l.split())) for l in open(sys.argv[1])]
kind=sys.argv[2]
als=(i,2,0);bs=(Z(-1,-1),2*i,Z(-2,-2))
def sc(A,f):return tuple(R(c*f) for c in A)
def ua(re,im):return (re+i*im, Z(-2,-2)*re+2*im,Z(2,2)*re)
if kind=='upper':
 w,L,D=t,x,y
 U=ua(D,L*(1-D**2)-1)
 V=ua(-L*D*(1-w),1-L-w*L+w*L**2*(1-D**2))
 rho=(sc(als,L*(1+D)),sc(bs,1),(L*(1-D),z,z),
      sc(als,1-w*L*(1+D)),sc(bs,1-w),(1-w*L*(1-D),z,z),
      sc(U,L),V)
else:
 m,D,E=t,x,y
 U=ua(D*(1+E),-E-D**2)
 V=ua(-D*(1-m*(1+E)),(1-m)*E-m*D**2)
 rho=(sc(als,1+D),sc(bs,1+E),(1-D,z,z),
      sc(als,1-m*(1+D)),sc(bs,1-m*(1+E)),(1-m*(1-D),z,z),
      U,V)
def mul(a,b):
 A,B,C=a;X,Y,Z=b
 return A*X,A*Y+B*X,A*Z+B*Y+C*X
@lru_cache(None)
def pw(j,k):
 if k==0:return R.one,z,z
 if k==1:return rho[j]
 y=pw(j,k//2); y=mul(y,y)
 return mul(y,rho[j]) if k%2 else y
def horner(rows,order):
 if not order:return R(sum(rows.values())),z,z
 k=order[0];g=defaultdict(dict)
 for key,v in rows.items():g[key[k]][key]=v
 last=max(g);out=(z,z,z)
 for h in sorted(g,reverse=True):
  if last>h:out=mul(out,pw(k,last-h))
  out=tuple(a+b for a,b in zip(out,horner(g[h],order[1:])))
  last=h
 return mul(out,pw(k,last))
P={}
for i,j,k,l,m,n,p,q,r,s,c in rows:
 assert r==s==0 and i+k+p>=6 and i+j+k+2*p+q==18 and p+q==8
 P[i,j,k,l,m,n,p,q]=c*(1<<(6-j-m))
jets=horner(P,(7,6,3,4,5,1,0,2))
for j,(P,path) in enumerate(zip(jets,sys.argv[3:])):
 if kind=='upper':
  assert all(b>=6 for a,b,c in P)
  P=R.from_dict({(a,b-6,c):v for (a,b,c),v in P.items()})
 else:assert all(b+c>=10 for a,b,c in P)
 # v=u/2. Reduce common factors from the first-order derivative to match existing TSV.
 d=6+j
 if j==1:
  assert all(v.x%2==v.y%2==0 for v in P.values())
  P=R.from_dict({k:Z(v.x//2,v.y//2) for k,v in P.items()})
  d-=1
 with open(path,'w') as f:
  f.write(str(d)+'\n')
  for K,c in sorted(P.items()):f.write(' '.join(map(str,K+(int(c.x),int(c.y))))+'\n')
 print(kind,j,len(P),flush=True)
