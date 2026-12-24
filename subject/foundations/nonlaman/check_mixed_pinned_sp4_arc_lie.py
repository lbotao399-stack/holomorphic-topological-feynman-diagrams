from itertools import combinations
import sympy as s
J=s.Matrix(4,4,lambda i,j: (1 if j>i else (-1 if i>j else 0)))
assert J.det()==1
basis=list(s.eye(4).columnspace())
N=[v*v.T*J for v in basis]
assert all(A*A==s.zeros(4) for A in N)
L=N+[N[i]*N[j]-N[j]*N[i] for i,j in combinations(range(4),2)]
assert all(A.T*J+J*A==s.zeros(4) for A in L)
rank=s.Matrix.hstack(*(A.reshape(16,1) for A in L)).rank()
assert rank==10
print('pinned four-arc intersection determinant',J.det(),'symplectic Lie rank',rank)
