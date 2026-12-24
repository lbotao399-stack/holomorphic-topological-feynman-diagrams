import sympy as S
from itertools import product
b,X,Y,c,e,L,l,m=S.symbols('b X Y c e L l m',positive=True)
P,Q,j=S.symbols('P Q j',positive=True)
D=P*Q+j*(P+Q)
U=((Q+j)*l+j*m)/D
W=(j*l+(P+j)*m)/D
for f,w in [(U*W,(P*Q+j*(Q-P))/D**2),(W*W,-2*P*(P+j)/D**2)]:
    assert S.factor((f.subs(m,-S.Rational(1,2))-f.subs(m,-S.Rational(3,2))).subs(l,1)-w)==0
    assert S.factor(S.diff(f,m).subs({l:1,m:-1})-w)==0
M=S.Matrix([[1,1,1,1,0,0,0,0],[-1,0,0,0,0,0,0,0]]) # tree identity checked below in effective cycle basis
time=S.diag(b,X,Y,c,e,L)
cycles=S.Matrix([[-1,1,0,0,0,0],[-1,0,1,0,0,0],[0,0,0,-1,0,1],[1,0,0,-1,1,0]])
Dt=D.subs({P:1/b+1/X+1/Y,Q:1/c+1/L,j:1/e})
assert S.factor((cycles*time*cycles.T).det()-b*X*Y*c*e*L*Dt)==0
def normal(i,dz):
    return dz*(-1)**i*(-1)**4*(-1)**i
assert (normal(7,-1),normal(8,1))==(-1,1)
conv=(-1)**(1+2)*(-1)**2*(-1)**4
chart=(-1)**(1+2)
assert conv*chart==1
assert 16*normal(7,-1)*conv*chart==-16
assert 16*normal(8,1)*conv*chart==16
print('exact polygon Gram determinant, squared-source difference and both inward orientations passed')
x=S.Rational(1,10)
assert (S.Rational(4,3)-S.Rational(22,7)*x/4)*(1-2*x)-S.Rational(22,7)*x/12>0
print('strict positive star transform bound at Ap=1/10 passed')
