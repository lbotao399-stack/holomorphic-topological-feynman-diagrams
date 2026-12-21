from sympy.polys.rings import ring
from sympy.polys.domains import ZZ
R,a,b,c,d,e,f,z,h1,h2,h3=ring("a,b,c,d,e,f,z,h1,h2,h3",ZZ)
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
 H=[[P[i][j]+(z*[h1,h2,h3][i2] if i==j else 0) for j in ids] for i2,i in enumerate(ids)]
 AH=adj(H)
 N=sgn*sum((l[i]*AH[k][m]*r[j] for k,i in enumerate(ids) for m,j in enumerate(ids)),R.zero)
 D=det(H)
 M=3*N*D.diff(z)-2*N.diff(z)*D
 assert (len(N),sum(k<0 for k in N.values()),len(M),sum(k<0 for k in M.values())) == ((205,0,2279,0) if idx==0 else (186,10,2127,303))
 for jj in range(3):
  ne=[k for m,k in M.items() if all(m[7+j]==0 for j in range(3) if j!=jj)]
  if idx==0: assert len(ne)>0 and all(k>0 for k in ne)

import sympy as S
t=S.symbols("t",positive=True)
assert S.simplify(12/S.pi*S.gamma(S.Rational(3,2))*S.gamma(S.Rational(7,2))/S.gamma(5))==S.Rational(15,32)
assert S.Rational(15,32)/9==S.Rational(5,96)
print("anisotropic Schwinger positivity and exact endpoint coarea beta factor pass")
