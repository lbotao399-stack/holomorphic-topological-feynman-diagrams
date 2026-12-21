from sympy.polys.rings import ring
from sympy.polys.domains import QQ_I as G
import sys
R,m,l=ring('m l',G); I=G(0,1)
A=open(sys.argv[1]).readlines();d=int(A[0]);P=R.zero
assert d==6 and len(A)==904
for row in A[1:]:
 i,j,k,a,b=map(int,row.split());P+=G(a,b)*(-1)**(j+k)*m**i*l**(j+2*k)
base=l**12*(1-l)**5*(1+l)**6*(1-(1+l)*m)
Q,r=P.div(base);assert not r and Q.degree(m)==5
S,n,L=ring('n L',G)
P1=sum((v*n**i*L**j*(1+L)**(5-i) for (i,j),v in Q.items()),S.zero)/64
print('terms',len(P),len(Q),len(P1), 'degree',P1.degree(n),P1.degree(L),flush=True)
P2=sum((v*(1-n)**i*L**j for (i,j),v in P1.items()),S.zero)
print('corner order',min(i+j for i,j in P2),flush=True)
assert (len(P),len(Q),len(P1),P1.degree(n),P1.degree(L),min(i+j for i,j in P2))==(154,63,78,5,12,5)
if len(sys.argv)>2:
 with open(sys.argv[2],'w') as f:
  for key,v in sorted(P1.items()):
   f.write(' '.join(map(str,key+(str(v.x),str(v.y))))+'\n')
