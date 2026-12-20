"""Exact ODE/pullback/primitive checks for the integrated local regular-tetra star.

Requires SymPy. This verifies a local shape coefficient, not the full four-terminal graph.
"""
import sympy as S

x,z,t,w,r=S.symbols("x z t w r")
R=S.Rational
C=lambda v:S.factor(S.cancel(v))

def zero(v):
    assert S.cancel(v)==0

def matrix_zero(M):
    assert all(S.cancel(x)==0 for x in M)

# State system theta=x*d/dx for the exact positive series S(x).
M=S.zeros(6)
M[0,1]=4
for j in range(1,5):
    M[j,j]=j*(x-2)/(j-x)
    if j<4:
        M[j,j+1]=-(4-j)*x/(j-x)
    M[j,j-1]=3*j*x/(16*(j-x))
row=S.Matrix([[R(1,4),2,-4,-16,0,0]])
M[5,:]=(row+2*M[1,:]+4*M[2,:])/8
M[5,5]=-R(3,2)
rr=[S.Matrix([[0,0,0,0,0,1]])]
for _ in range(4):
    rr.append((x*rr[-1].diff(x)+rr[-1]*M).applyfunc(S.cancel))
rows=S.Matrix.vstack(*rr)
assert rows[:4,:].subs(x,R(1,2)).rank()==4

cub=x**3+4*x**2-12*x+16
q=[
3*x*(x-2)**2*(35*x**5+120*x**4-1264*x**3+3232*x**2-4528*x+1920),
107*x**8-274*x**7-4088*x**6+28352*x**5-83152*x**4+136544*x**3-126208*x**2+55040*x-6144,
4*(x-2)*(9*x**7-27*x**6-286*x**5+1884*x**4-4872*x**3+6736*x**2-4704*x+1152),
4*(x-4)*(x-3)*(x-2)**2*(x-1)*cub,
]
coef=S.Poly(sum(q[i]*w**i for i in range(4))*(2*w+3),w)
matrix_zero(sum((coef.nth(i)*rr[i] for i in range(5)),S.zeros(1,6)))

b1=(x-2)*(7*x**2-31*x+18)/(x*(x-4)*(x-3)*(x-1))
b0=(35*x**4-310*x**3+1008*x**2-1432*x+720)/(4*x*(x-4)*(x-3)*(x-2)**2*(x-1))
rho=x**3*(x-4)*(x-3)*(x-2)**2*(x-1)/cub
a=S.diff(rho,x)/rho
monic3=[q[0],x*(q[1]+q[2]+q[3]),x*x*(q[2]+3*q[3]),x**3*q[3]]
for n,v in enumerate((b0.diff(x)+a*b0,b1.diff(x)+b0+a*b1,b1+a)):
    zero(v-monic3[n]/monic3[3])
assert S.limit(x**2*b0,x,0).is_finite
assert S.limit(x*b1,x,0).is_finite
# rho vanishes to 3rd order at 0 and analytic Y has only O(x^-2) RHS,
# so the integration constant in rho*(Y''+b1 Y'+b0 Y) vanishes.
assert S.limit(rho/x**3,x,0)!=0
print('rank-four cyclic relation and homogeneous rank-two reduction verified')

def resonance(A,B,exponent,other):
    gap=other-exponent
    aa=[S.expand(S.series(A,t,0,gap+1).removeO()).coeff(t,k) for k in range(gap+1)]
    bb=[S.expand(S.series(B,t,0,gap+1).removeO()).coeff(t,k) for k in range(gap+1)]
    cp=[S.Integer(1)]
    ind=lambda g:g*(g-1)+aa[0]*g+bb[0]
    assert ind(exponent)==ind(other)==0
    for j in range(1,gap+1):
        v=C(sum((aa[k]*(exponent+j-k)+bb[k])*cp[j-k] for k in range(1,j+1)))
        if j==gap:return v
        cp.append(-v/ind(exponent+j))
for i,lo,hi,want in [(0,-2,0,R(3,16)),(2,-1,2,-R(9,8)),(3,-1,0,R(9,8))]:
    assert resonance(t*b1.subs(x,i+t),t*t*b0.subs(x,i+t),lo,hi)==want
for i in (1,4):
    assert S.limit((x-i)*b1,x,i)==1
    assert S.limit((x-i)**2*b0,x,i)==0
assert resonance(2-b1.subs(x,1/t)/t,b0.subs(x,1/t)/t**2,R(5,2),R(7,2))==0
print('Frobenius logs at x=0,1,2,3,4; no log at infinity')

# Full rational rank-two gauge U = gauge*(Y'+fY), then z=(x-2)^2.
f=2/x-R(1,2)/(x-1)+1/(x-2)+1/(x-3)-1/(x-4)
gauge=x*(x-1)*(x-3)*(x-4)/(x-2)
M2=S.Matrix([[0,1],[-b0,-b1]])
u=S.Matrix([[gauge*f,gauge]])
u1=(u.diff(x)+u*M2).applyfunc(S.cancel)
u2=(u1.diff(x)+u1*M2).applyfunc(S.cancel)
G=S.Matrix.vstack(u,u1)
A=1/z+1/(z-1)+1/(z-4)
B=3*(5*z-8)/(16*z*(z-1)*(z-4))
Z=(x-2)**2
A2=C(A.subs(z,Z)*Z.diff(x)-Z.diff(x,2)/Z.diff(x))
B2=C(B.subs(z,Z)*Z.diff(x)**2)
matrix_zero(u2+A2*u1+B2*u)
ar=- (x-2)/(3*x)
br=- 2*(x-4)*(x-1)/(9*x)
matrix_zero(ar*u+br*u1-S.Matrix([[1,0]]))
assert C(ar-br.diff(x)-br/(2*x))==(x-4)/(9*x**2)

# Vidunas–Filipuk H12, in coordinate old=4/z-1.
P=3*z**3-36*z**2+96*z-64
Q=(3*z-4)*(9*z**3-72*z**2+192*z-128)
T=27*z**6*(z-4)**2*(z-1)/P**3
zero(T-1-Q**2/P**3)
old=4/z-1
zero(T-27*old**2*(old-3)/(4*(old**3-3*old**2+1)**3))
P0=(1-R(3,2)*t)/(t*(1-t))
Q0=-R(5,144)/(t*(1-t))
T1=T.diff(z)
Astar=C(P0.subs(t,T)*T1-T1.diff(z)/T1)
Bstar=C(Q0.subs(t,T)*T1*T1)
h=-P.diff(z)/(4*P)
zero(Astar-2*h-A)
zero(Bstar-Astar*h+h*h-h.diff(z)-B)
print('rational H12 elliptic pullback and local integral inverse gauge verified')

# Real elliptic family, verified by polynomial exact-differential reduction.
X=S.Symbol("X")
g2=-P/3;g3=Q/27
F=4*X**3-g2*X-g3
zero(g2**3-27*g3**2+z**6*(z-4)**2*(z-1))
zero(F.subs(z,4)-4*(X-R(8,3))*(X+R(4,3))**2)
GM=S.Matrix([
    [-(3*z**2-12*z+8)/(4*z*(z-4)*(z-1)), -3/(2*z*(z-4)*(z-1))],
    [-P/(24*z*(z-4)*(z-1)), (3*z**2-12*z+8)/(4*z*(z-4)*(z-1))]
])
r0,r1,r2=S.symbols("r0 r1 r2")
E=r0+r1*X+r2*X**2
for j in (0,1):
    e=S.Poly((GM[j,0]+GM[j,1]*X)*F+E.diff(X)*F-E*F.diff(X)/2+X**j*F.diff(z)/2,X)
    sol=S.solve(e.all_coeffs(),[r0,r1,r2],simplify=False)
    assert len(sol)==3
    zero(e.as_expr().subs(sol))
m0=S.Matrix([[1,0]]);m1=m0*GM;m2=m1.diff(z)+m1*GM
matrix_zero(m2+A*m1+B*m0)
print('independent exact real elliptic family Gauss–Manin reduction verified')

# Algebraic linear primitive obstruction (reasoning in companion note).
solver=[A2-1/x, R(1,4)/x**2+A2/(2*x)+A2.diff(x)-B2]
for i in (1,2,3,4):
    assert S.limit((x-i)*solver[0],x,i)==1
    assert S.limit((x-i)**2*solver[1],x,i)==-1
assert S.limit(x*solver[0],x,0)==0
assert S.limit(x**2*solver[1],x,0)==-R(1,4)
assert S.limit(x*solver[0],x,S.oo)==4
assert S.limit(x**2*solver[1],x,S.oo)==-6
print('rational primitive obstruction pole and infinity coefficients verified')
