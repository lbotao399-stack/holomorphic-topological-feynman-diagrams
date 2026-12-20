"""Rank-two exact check of single-radical projected-frame transgression."""
import sympy as S
a,b=S.symbols("a b",positive=True)
C=S.Matrix([[1,0,1],[0,1,1]])
V0=S.diag(a,b,1)*C.T
Pi=V0*(V0.T*V0).inv()*V0.T
W=Pi*C.T
G=(W.T*W).applyfunc(S.factor)
u=W[:,0]
v=W[:,1]-u*G[0,1]/G[0,0]
V=S.Matrix.hstack(u,v).applyfunc(S.factor)
D=(V.T*V).applyfunc(S.factor)
den=S.factor(D.det())
z=(a*b,a,b)
assert S.factor(den-sum(z)**2/sum(t*t for t in z))==0
assert D[0,1]==D[1,0]==0
def form(q):
 return (D.inv()*V.T*V.diff(q)).applyfunc(S.factor)
A,B=form(a),form(b)
A0=(D.inv()*D.diff(a)/2).applyfunc(S.factor)
B0=(D.inv()*D.diff(b)/2).applyfunc(S.factor)
na=S.factor((D*(A-A0))[0,1])
nb=S.factor((D*(B-B0))[0,1])
left=S.factor(nb.diff(a)-na.diff(b)-(den.diff(a)*nb-den.diff(b)*na)/(2*den))
right=S.factor((D*(B.diff(a)-A.diff(b)+A*B-B*A))[0,1])
assert S.factor(left-right)==0
assert right!=0
print("exact determinant and nonzero rank-two single-radical transgression")
