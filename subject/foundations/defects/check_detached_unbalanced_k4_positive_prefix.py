from itertools import combinations
import sympy as S

E=list(combinations(range(4),2))
H=S.Matrix(6,4,lambda e,i:int(i==E[e][1])-int(i==E[e][0]))
R=H.copy()
R[0,0]=1
assert H.rank()==3 and R.rank()==4
C=S.Matrix.hstack(*H.T.nullspace()).T
assert C==S.Matrix([[1,-1,0,1,0,0],[1,0,-1,0,1,0],[0,1,-1,0,0,1]])
a,b,c,d,e,f=S.symbols("a:f")
u,v,w=S.symbols("u v w")
X=S.Matrix(S.symbols("x:4"))
J=C*S.diag(*list(H*S.Matrix([0,u,v,w])))
P=R.T*S.diag(a,b,c,d,e,f)*R
raw=S.zeros(3,4).row_join(J[:,1:]).col_join(R.row_join(S.diag(*list(R*X))[:,1:]))
D=S.factor(raw.det(method="domain-ge"))
assert D==-2*u*(v*X[0]-v*X[3]-w*X[0]+w*X[2])*(-u*X[2]+u*X[3]+v*X[1]-v*X[3]-w*X[1]+w*X[2])
adj=P.adjugate()
W=sum(S.diff(D,X[i],X[j])*adj[i,j]/2 for i in range(4) for j in range(4))
assert S.expand(W-8*a*u*(b*v+c*w)*(d*(u-v)+e*(u-w)))==0
print("Exact incidence ranks, cycle orientation, determinant, and Wick polynomial verified.")
