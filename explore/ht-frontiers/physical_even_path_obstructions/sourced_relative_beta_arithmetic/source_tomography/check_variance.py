from sympy import Matrix, Rational, diag
from math import comb
d=7
b=Matrix([0]*d+[1])
C=(2*d+1)*comb(2*d,d)**2
prev=None
for N in (8,16,32):
 M=Matrix(d+1,N,lambda k,j:Rational((j+1)**(k+1)-j**(k+1),(k+1)*N**(k+1)))
 G=N*M*M.T
 w=N*M.T*G.inv()*b
 v=(w.dot(w))/N
 assert M*w==b and v==(b.T*G.inv()*b)[0] and v>C
 if prev is not None: assert v<prev
 prev=v
 print(N, 'exact variance coefficient',v, 'ratio to continuous floor',float(v/C))
print('Continuous variance floor:',C)
print('Deterministic density-error floor:',2**(2*d-1))
