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
 l=[v-w,0,w,-v];r=[0,v-w,w-u,u-v]
 H=[[P[i][j] for j in ids] for i in ids]
 A=adj(H)
 N=sum((l[i]*A[k][m]*r[j] for k,i in enumerate(ids) for m,j in enumerate(ids)),R.zero)
 for q,j in enumerate(ids):
  Q=sgn*(N*A[q][q]+sum((l[i]*A[k][q] for k,i in enumerate(ids)),R.zero)*sum((A[q][k]*r[i] for k,i in enumerate(ids)),R.zero))
  actual=(len(Q),sum(k<0 for k in Q.values()),max(m[0] for m in (u*Q).keys()))
  expected={(0,1):(226,0,1),(0,2):(240,0,2),(0,3):(240,0,2),(2,0):(196,16,4),(2,1):(252,74,4),(2,3):(242,0,4)}
  assert actual==expected[idx,j]
print('all single-axis adjugate and reflected-edge degrees pass')
