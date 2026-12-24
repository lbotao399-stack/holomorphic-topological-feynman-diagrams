import sympy as S
from fractions import Fraction as F
E=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3),(0,4),(4,1),(0,5),(5,1)]
base=[S.Rational(i) for i in (2,3,4,5,6,7)]
s=[S.Rational(11),S.Rational(13)]
alpha=[S.Rational(2,3),S.Rational(1,7)]
t=base+[s[i]*q for i in range(2) for q in (alpha[i],1-alpha[i])]
D=S.Matrix([[int(v==j)-int(u==j) for j in range(1,6)] for u,v in E])
C=S.Matrix([[1,-1,0,1,0,0,0,0,0,0],[1,0,-1,0,1,0,0,0,0,0],[0,1,-1,0,0,1,0,0,0,0],[-1,0,0,0,0,0,1,1,0,0],[-1,0,0,0,0,0,0,0,1,1]])
assert C*D==S.zeros(5,5)
D0=D[:6,:3]
L0=D0.T*S.diag(*[1/x for x in base])*D0
a=1/base[0]
G=(L0.inv()[0,0])**-1
M=C*S.diag(*t)*C.T
M0=C[:3,:6]*S.diag(*base)*C[:3,:6].T
assert M.det()/M0.det()==S.prod(s)*(G+sum(1/x for x in s))/G
gamma=S.Rational(1,2)
V=(D.T*S.diag(*[1/x for x in t])*D).inv()*S.Matrix([1-gamma,0,0,gamma,gamma])
Fload=1+gamma*sum(x-S.Rational(1,2) for x in alpha)
assert V[0]==Fload/(G+sum(1/x for x in s))
assert S.cancel((V[3]/t[6])-((V[0]-V[3])/t[7]))==gamma
p,q=S.symbols('p q')
assert S.integrate((1+(p+q-1)/2)**3,(p,0,1),(q,0,1))==S.Rational(9,8)
m=S.symbols('m',integer=True,positive=True)
assert S.simplify(S.expand_func(S.gamma(m+S.Rational(1,2))*S.gamma(S.Rational(7,2))/(S.sqrt(S.pi)*S.gamma(m+S.Rational(7,2))))-15/((2*m+1)*(2*m+3)*(2*m+5)))==0
assert F(1,9)*F(1,4)*F(9,8)*(F(1,7)+F(1,3))==F(5,336)
edges=E+[(7,6),(6,0),(7,0)]
chi=[-1,-1,1,-1,-1,1,1,1,1,1,1,1,1]
for v in range(7):
 assert S.prod(z for e,z in zip(edges,chi) if v in e)==(-1)**(1+sum(e[0]==v for e in edges))
print('exact sourced-ear Gram, passive-source transfer, beta ratio, and physical parity pass')
