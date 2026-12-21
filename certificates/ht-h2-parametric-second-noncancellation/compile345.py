from sympy.polys.domains import ZZ_I as Z
from sympy.polys.rings import ring
from functools import lru_cache
from collections import defaultdict
import sys
R,m,D,E=ring('m D E',Z); i=Z(0,1); z=R.zero; K=6
rows=[tuple(map(int,l.split())) for l in open(sys.argv[1])]
b0=1-i; xx=-b0
av=[i,2,0,0,0,0]
bv=[-1-i]+[b0*xx**k for k in range(1,K)]
fv=[1,-2-2*i]+[-b0*xx**k for k in range(2,K)]
def scale(A,B):return tuple(R(a*B) for a in A)
def sr(re,im):return tuple(R(a*re+b*im) for a,b in zip(fv,av))
U=sr(D*(1+E),-E-D**2)
V=sr(-D*(1-m*(1+E)),(1-m)*E-m*D**2)
one=(R.one,)+(z,)*5
rho=(scale(av,1+D),scale(bv,1+E),scale(one,1-D),
     scale(av,1-m*(1+D)),scale(bv,1-m*(1+E)),scale(one,1-m*(1-D)),U,V)
def mul(A,B):
 ans=[z]*K
 for j,a in enumerate(A):
  if a:
   for l in range(K-j):
    if B[l]:ans[j+l]=ans[j+l]+a*B[l]
 return tuple(ans)
@lru_cache(None)
def pw(j,k):
 if k==0:return one
 if k==1:return rho[j]
 c=pw(j,k//2);q=mul(c,c)
 return mul(q,rho[j]) if k%2 else q
def horner(rows,order):
 if not order:return (R(sum(rows.values())),)+(z,)*5
 k=order[0];g=defaultdict(dict)
 for key,v in rows.items():g[key[k]][key]=v
 last=max(g);out=(z,)*K
 for h in sorted(g,reverse=True):
  if last>h:out=mul(out,pw(k,last-h))
  out=tuple(a+b for a,b in zip(out,horner(g[h],order[1:])))
  last=h
 return mul(out,pw(k,last))
P={}
for i0,j,k,l,n,o,p,q,r,s,c in rows:
 assert r==s==0 and p+q==8 and i0+j+k+2*p+q==18
 P[i0,j,k,l,n,o,p,q]=c*(1<<(6-j-n))
ans=horner(P,(7,6,3,4,5,1,0,2))
assert all(j+k>=10 for Q in ans for i0,j,k in Q)
# Independent low-order artifact byte-match.
for k,path in enumerate(sys.argv[3:6]):
 Q=ans[k]; d=6+k
 if k==1:
  assert all(c.x%2==0 and c.y%2==0 for c in Q.values())
  Q=R.from_dict({key:Z(c.x//2,c.y//2) for key,c in Q.items()});d-=1
 text=str(d)+'\n'+''.join(' '.join(map(str,key+(int(c.x),int(c.y))))+'\n' for key,c in sorted(Q.items()))
 assert text==open(path).read()
with open(sys.argv[2],'w') as f:
 f.write(str(64*400**5)+'\n')
 for key in sorted(set().union(*(set(Q) for Q in ans[3:]))):
  w=[int(x)*400**(5-k) for k in range(3,6) for q in [ans[k].get(key,Z.zero)] for x in [q.x,q.y]]
  f.write(' '.join(map(str,key+tuple(w)))+'\n')
print('exact sparse truncation sizes',*[len(a) for a in ans],flush=True)
