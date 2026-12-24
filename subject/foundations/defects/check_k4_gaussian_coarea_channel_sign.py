from sympy.polys.rings import ring
from sympy.polys.domains import ZZ
R,a,b,c,d,e,f,z=ring("a,b,c,d,e,f,z",ZZ)
def det(A):
    n=len(A)
    if n==1:return A[0][0]
    return sum(((-1)**j*A[0][j]*det([row[:j]+row[j+1:] for row in A[1:]]) for j in range(n)),R.zero)
def adj(A):
    n=len(A)
    return [[(-1)**(i+j)*det([[A[k][l] for l in range(n) if l!=i] for k in range(n) if k!=j]) for j in range(n)] for i in range(n)]
L=[[a+d+e,-d,-e],[-d,b+d+f,-f],[-e,-f,c+e+f]]
P=[[a+b+c,a,-b,-c],[a,a+d+e,-d,-e],[-b,-d,b+d+f,-f],[-c,-e,-f,c+e+f]]
for idx,src,sgn in [(0,0,-1),(2,1,1)]:
 u,v,w=(row[src] for row in adj(L))
 ids=[i for i in range(4) if i!=idx]
 l=[v-w,0,w,-v]; r=[0,v-w,w-u,u-v]
 H=[[P[i][j]+(z if i==j else 0) for j in ids] for i in ids]
 AH=adj(H)
 N=sgn*sum((l[i]*AH[k][m]*r[j] for k,i in enumerate(ids) for m,j in enumerate(ids)),R.zero)
 D=det(H)
 M=3*N*D.diff(z)-2*N.diff(z)*D
 assert (len(N),sum(k<0 for k in N.values()),len(M),sum(k<0 for k in M.values())) == ((143,0,900,0) if idx==0 else (153,0,966,101))
 if idx==2:
  from math import prod
  args=[64,16,256,8,32,1,2]
  assert sum(k*prod(q**i for q,i in zip(args,powers)) for powers,k in M.items()) == -1926082161770496
  assert [sum(k for m,k in M.items() if m[-1]==j) for j in range(5)] == [4096,7424,4992,1472,160]
from fractions import Fraction as Q
assert Q(1,2*2000**3*10**6*60*1000*32*3)>Q(1,10**24)
print("exact active positivity, mixed obstruction and active lower bound pass")
