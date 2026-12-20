import sympy as s
from itertools import combinations,product
E=list(combinations(range(4),2))
H=s.Matrix(6,4,lambda i,j:int(j==E[i][1])-int(j==E[i][0]))
C=s.Matrix.hstack(*H.T.nullspace()).T
a,b,c,d,e,f,p,q=s.symbols('a b c d e f p q')
g=[a,b,c,d,e,f];X=s.Matrix(s.symbols('x:4'));u,v,w=s.symbols('u v w')
J=C*s.diag(*list(H*s.Matrix([0,u,v,w])));R=H.copy();R[1,0]=1
W0=s.zeros(3,4).row_join(J[:,1:]).col_join(R.row_join(s.diag(*list(R*X))[:,1:])).det(method='domain-ge')
A=(R.T*s.diag(*g)*R+s.diag(p,q,0,0)).adjugate()
W=sum(s.diff(W0,X[i],X[j])*A[i,j]/2 for i in range(4) for j in range(4))
assert s.factor((W+8*b*b*v*v*(a*u+c*w)+2*b*u*v*(a*u+b*v+c*w)*(p+q)+2*b*u*u*v*p*q).subs({
    d:(b*v+f*(v-w))/(u-v),e:(c*w-f*(v-w))/(u-w)}))==0
low=E+[(0,4),(4,1)]+[(4,5),(4,6),(4,7),(5,6),(5,7),(6,7)]
edges=low+[(8,0)]
chi=(-1,-1,1,-1,-1,1,-1,1,-1,-1,1,-1,-1,1,1)
from math import prod
for j in range(8):
    assert prod(z for z,eij in zip(chi,edges) if j in eij)==(-1)**(1+sum(i==j for i,k in edges))
from fractions import Fraction as Q
assert Q(1,2)*2*Q(1,84)*Q(1,6)==Q(1,504)
assert Q(1,504)>Q(1,10**6)
print('Exact endpoint-loaded mixed Wick sign, named physical parity and finite-width margin verified.')
