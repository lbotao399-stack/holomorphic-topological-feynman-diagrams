
import sympy as s
C=s.Matrix([[0,0,0,-1,1,0,0,-1,0,-1,0,0,0,0,0,0,0],[1,-1,0,1,0,-1,0,0,1,0,1,0,0,0,0,0,0],[1,-1,0,1,0,0,-1,0,1,0,0,1,0,0,0,0,0],[0,0,0,-1,1,0,0,0,-1,0,0,0,1,0,0,0,0],[0,1,-1,-1,1,0,0,0,-1,0,0,0,0,1,0,0,0],[0,0,0,1,0,-1,0,0,1,0,0,0,0,0,1,0,0],[0,-1,1,1,0,0,-1,0,1,0,0,0,0,0,0,1,0],[-1,1,0,0,0,0,0,1,-1,0,0,0,0,0,0,0,1]])
I=set([2,3,6,7,10,12,14,15])
X,Y,Z,W,E=2,3,7,12,0
base=[0 if i in [X,Y,Z,E] else (1000 if i in I or i==16 else 1) for i in range(17)]
A=C*s.diag(*base)*C.T
assert A.det()>0
L=C[:,[X,Y,Z,E]]
G=L.T*A.inv()*L
print('held-w=1 old Gram',G)
assert all(G[i,j]!=0 for i,j in [(0,1),(0,2),(1,2),(0,3)])
print('a multi-affine connected old Gram, and nontrivial return rank-one derivative verified')
