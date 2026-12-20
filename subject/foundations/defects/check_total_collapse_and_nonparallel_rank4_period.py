import sympy as S

# Original ordered edges b,a1,d1,a2,d2,c,e,a3,d3.
G=S.Matrix([[-1,0,0,0,0],[0,0,-1,0,0],[-1,0,1,0,0],[0,0,0,-1,0],[-1,0,0,1,0],[0,-1,0,0,0],[1,-1,0,0,0],[0,0,0,0,-1],[0,-1,0,0,1]])
C=S.Matrix([[-1,1,1,0,0,0,0,0,0],[-1,0,0,1,1,0,0,0,0],[0,0,0,0,0,-1,0,1,1],[1,0,0,0,0,-1,1,0,0]])
I=[2,4,6,8]
assert C*G==S.zeros(4,5)
assert (G.row_join(S.eye(9)[:,I]).det(),C[:,I].det())==(-1,-1)
b,X,Y,c,Z,sigma=S.symbols("b X Y c Z sigma",positive=True)
P=1/b+1/X+1/Y; Q=1/c+1/Z; D=P+Q+P*Q
T=S.diag(b,X,0,Y,0,c,1,Z,0)
assert S.factor((C*T*C.T).det()-b*c*X*Y*Z*D)==0

# On e=1, real row order b,X,Y,c,e,Z and time order b,X,Y,c,Z.
g=S.Matrix([[1,0],[1,0],[1,0],[0,1],[1,-sigma],[0,1]])
unit=S.eye(6)
# H b has real time rows X,Y,c,Z, H c has b,X,Y,Z.
real_b=g.row_join(unit[:,[1,2,3,5]]).det()
real_c=g.row_join(unit[:,[0,1,2,5]]).det()
assert S.factor(real_b-sigma)==0
assert S.factor(-real_c-1)==0  # c crosses b,X,Y.
# Slice orientation: db ds1 dX ds2 dY dc ds3 dZ.
slot_order=[1,3,6,0,2,4,5,7]
assert sum(slot_order[i]>slot_order[j] for i in range(8) for j in range(i+1,8))==7

P,Q=S.symbols("P Q",positive=True)
lhs=Q*((P+1)*(Q+1)+2)+3*P*(Q+1)
assert S.expand(lhs-(P*Q**2+4*P*Q+Q**2+3*Q+3*P))==0
R=S.Rational
def beta(a,b): return S.gamma(a)*S.gamma(b)/S.gamma(a+b)
poly={(1,2):1,(1,1):4,(0,2):1,(0,1):3,(1,0):3}
total=sum(v*beta(2+j,R(5,2)-j)*beta(i+j,2-i) for (i,j),v in poly.items())
assert S.simplify(total-R(4,3))==0
mass=S.gamma(R(3,2))*S.gamma(R(1,2))**2/S.gamma(R(5,2))*S.gamma(R(3,2))*S.gamma(R(1,2))/S.gamma(2)
assert S.simplify(mass-S.pi**2/3)==0
assert S.simplify(-128/S.pi*S.pi/32*mass*total+16*S.pi**2/9)==0
print("Complementary incidence, projective orientation, and both signed spatial-slot coefficients passed.")
print("Exact 2D conductance beta reduction: signed nonparallel period = -16*pi^2/9.")
