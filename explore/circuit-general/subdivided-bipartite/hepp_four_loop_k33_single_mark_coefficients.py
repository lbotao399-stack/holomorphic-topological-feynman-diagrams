from fractions import Fraction as F
from math import prod
from sympy import Matrix
P=[(0,2,-2,2,-2,0),(-4,1,2,0,-1,2),(-1,0,2,-2,2,-1),
   (2,1,1,-1,0,-3),(2,0,-1,0,-1,0)]
G=[[F(20912,1575),-F(424,315)],[-F(739,135),F(1403,2520)],
   [-F(4639,315),F(179,120)],[F(26239,3150),-F(101,120)],
   [F(1793,28350),-F(19,3024)]]
def B(l):
 a=(l[0],l[4],l[5]);b=(l[1],l[2],l[3]);x=sum(a)*F(1,3)
 u=tuple(t-x for t in a);v=tuple(t+x for t in b)
 A=u[1]-u[2];D=v[1]-v[2]
 p=sum(t*t for t in u);r=sum(t*t for t in v)
 return (A*D*x*(p-r),A*D*(prod(u)+prod(v)),A*D*x*x*(u[0]+v[0]),
         A*D*(u[0]*p+v[0]*r),A*D*(u[0]*r+v[0]*p))
M=Matrix([B(l) for l in P]);assert M.det()==-917504
T=M.inv()*Matrix(G)
assert T.tolist()==[[F(281,56700),-F(31,60480)],
 [-F(5783,56700),F(157,15120)],[F(4,175),-F(1,420)],
 [-F(4187,113400),F(227,60480)],[F(3529,22680),-F(953,60480)]]
L=(0,1,1,-2,-1,1)
assert tuple(Matrix([B(L)])*T)==(-F(37,21),F(5,28))
print(T,'held-out',L, (-F(37,21),F(5,28)))
