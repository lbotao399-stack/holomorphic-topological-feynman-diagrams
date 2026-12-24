from sympy.polys.domains import ZZ_I as Z
from sympy.polys.rings import ring
from functools import lru_cache
from collections import defaultdict
import sys
A,B=1001,1000
S=A*A+B*B;D=B*S
a=Z(0,A*S);b=Z(-B*A*A,-A*B*B);f=a*b-b*D
R,m,X,Y=ring('m X Y',Z)
rho=(a*(1+X),b*(1+Y),D*(1-X),
     a*(1-m*(1+X)),b*(1-m*(1+Y)),D*(1-m*(1-X)),
     f*X*(1+Y)+a*D*(-Y-X*X),
     -f*X*(1-m*(1+Y))+a*D*((1-m)*Y-m*X*X))
@lru_cache(None)
def pw(j,k):return rho[j]**k
def horner(rows,order):
 if not order:return R(sum(rows.values()))
 h=order[0];g=defaultdict(dict)
 for k,c in rows.items():g[k[h]][k]=c
 last=max(g);out=R.zero
 for j in sorted(g,reverse=True):
  if j<last:out*=pw(h,last-j)
  out+=horner(g[j],order[1:]);last=j
 return out*pw(h,last)
P={}
for i,j,k,l,m,n,p,q,r,s,c in (tuple(map(int,l.split())) for l in open(sys.argv[1])):
 assert r==s==0 and i+j+k+l+m+n+2*p+2*q==28 and i+j+k+2*p+q==18
 P[i,j,k,l,m,n,p,q]=c
Q=horner(P,(7,6,3,4,5,1,0,2))
assert all(j+k>=10 for i,j,k in Q)
with open(sys.argv[2],'w') as f:
 f.write(str(D**28)+'\n')
 for k,c in sorted(Q.items()):f.write(' '.join(map(str,k+(int(c.x),int(c.y))))+'\n')
print('nonreal target P',len(Q),[Q.degree(z) for z in (R.gens[0],R.gens[1],R.gens[2])],flush=True)
