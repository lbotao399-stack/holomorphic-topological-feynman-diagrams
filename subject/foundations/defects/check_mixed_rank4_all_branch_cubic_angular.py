import sympy as S
from fractions import Fraction as F
from itertools import permutations
A,u,X,s,q=S.symbols("A u X s q",real=True)
a,b,Da,Db=S.symbols("a b Da Db",positive=True)
N=sum(S.exp(-(A-eta*u)**2/X)*S.sin(q*((1-s)*A+s*eta*u)) for eta in (-1,1))
D=sum(eta*S.exp(-(A-eta*u)**2/X)*S.sin(q*((1-s)*A+s*eta*u)) for eta in (-1,1))
N0=2*S.exp(-u*u/X)*((1-s)*q*S.cos(q*s*u)+2*u/X*S.sin(q*s*u))
D0=2*S.exp(-u*u/X)*S.sin(q*s*u)
assert S.simplify(S.diff(N,A).subs(A,0)-N0)==0
assert S.simplify(D.subs(A,0)-D0)==0
Fa,Fb=u*Da/a,u*Db/b
Fpa=Da/a*(1-2*u*u/a)
assert S.factor(S.det(S.Matrix([[-1,b/a],[2*Fb*Fa,Db*Fpa]]))+Db*Da/a)==0
# Three absorbed split spectators require their three dX columns.
h,x1,x2,x3,x4=S.symbols("h x1 x2 x3 x4",positive=True)
V=S.Matrix([[-h]+[S.Integer(i==j)*h*b/x for j,x in enumerate((x1,x2,x3,x4))] for i in range(4)])
db=S.factor(V[:,[0,2,3,4]].det())
da=S.factor(V[:,[1,2,3,4]].det())
assert S.factor(da/db+b/x1)==0
assert S.factor(db + b**3*h**4/(x2*x3*x4))==0
# Exact alpha allocation of b-time integration, and large time power slacks.
assert F(5,4)+3*F(3,4)==F(7,2)
assert -F(5,2)+F(5,4)<-1 and -F(3,2)-1+F(3,4)<-1
for perm in permutations([0,1,2]):
    edges=sum(([2*k,2*k+1] for k in perm),[])
    assert sum(edges[i]>edges[j] for i in range(6) for j in range(i+1,6))%2==0
for qi in (F(1,10),F(1,20),F(1,40)):
    assert 0 < qi*2 < 1 < F(3,2)
print("Exact rank-four hol minors, parity/block symmetry, N/D Gaussian spectators and contracted wedge passed.")
print("Spectator time exponents and explicit positive phase intervals passed.")

for m in range(3,30):
    allocated=1-F(3,4*(m-1))
    assert F(5,4)+(m-1)*allocated==m-F(1,2)
    assert -F(5,2)+allocated<-1 and m-1>=2
m=S.symbols("m", positive=True)
assert S.simplify(S.Rational(5,4)+(m-1)*(1-S.Rational(3,4)/(m-1))-(m-S.Rational(1,2)))==0
print("All-rank corollary: exact symbolic b-exponent allocation passed.")
