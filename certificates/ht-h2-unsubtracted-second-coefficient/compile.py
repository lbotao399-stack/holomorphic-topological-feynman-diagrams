from sympy.polys.domains import ZZ_I as Z
from sympy.polys.rings import ring
from functools import lru_cache
import sys
rows=[tuple(map(int,l.split())) for l in open(sys.argv[1])]
kind=sys.argv[2]
R,t,x,y=ring('t x y',Z); a=Z(0,1); b=Z(-1,-1)
lifts=[]
if kind=='lower':
 m,D,E=t,x,y
 rho=(a*(1+D),b*(1+E),1-D,a*(1-m*(1+D)),b*(1-m*(1+E)),1-m*(1-D),
 D*(1+E)-a*(E+D**2),-D*(1-m*(1+E))+a*((1-m)*E-m*D**2))
else:
 w,L,D=t,x,y
 rho=(a*(1+D),R(b),1-D,a*(1-w*L*(1+D)),b*(1-w),1-w*L*(1-D),
 D+a*(L*(1-D**2)-1),-L*D*(1-w)+a*(1-L-w*L+w*L**2*(1-D**2)))
@lru_cache(None)
def pw(i,j):return rho[i]**j
M=max(r[1]+r[4] for r in rows)
P=R.zero
for i,j,k,l,m,n,p,q,r,s,c in rows:
 assert i+j+k+2*p+q==18 and i+k+p>=6
 z=(1<<(M-j-m))*c*R.one
 for h,v in enumerate((i,j,k,l,m,n,p,q)):
  if v:z*=pw(h,v)
 if kind=='upper':z*=x**(i+k+p-6)
 P+=z
if kind=='lower':assert all(q+r>=10 for p,q,r in P),P
with open(sys.argv[3],'w') as f:
 f.write(str(M)+'\n')
 for K,c in sorted(P.items()):
  f.write(' '.join(map(str,K+(int(c.x),int(c.y))))+'\n')
print(kind,P.degree(t),P.degree(x),P.degree(y),len(P),M,flush=True)

