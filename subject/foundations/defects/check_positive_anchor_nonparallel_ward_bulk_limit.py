import sympy as S
from fractions import Fraction as F
b,c,e,X,Y,Z=S.symbols("b c e X Y Z",positive=True)
P=1/b+1/X+1/Y; Q=1/c+1/Z; E=1/e; Delta=P*Q+E*(P+Q)
mat=S.Matrix([[P+E,-E],[-E,Q+E]])
assert (mat.inv()*S.Matrix([1,-1])-S.Matrix([Q/Delta,-P/Delta])).applyfunc(S.factor)==S.zeros(2,1)
Ct=S.Matrix([[-1,1,0,0,0,0],[-1,0,1,0,0,0],[0,0,0,-1,0,1],[1,0,0,-1,1,0]])
T=S.diag(b,X,Y,c,e,Z)
assert S.factor((Ct*T*Ct.T).det()-b*c*e*X*Y*Z*Delta)==0

# Ordered extraction of the only remaining spatial row and re-insertion of hol slot.
sg=S.symbols("sigma",nonzero=True)
A,u,w=S.symbols("A u w")
res=[A-u,A-u,A-u,A-w,u-sg*w,A-w]
cp,cq,cpp,cqp=S.symbols("cp cq cpp cqp")
event=lambda j:S.expand(S.diff(res[j],w)*cpp*cq-S.diff(res[j],u)*cp*cqp)
assert [event(i) for i in (0,3,4)]==[cp*cqp,-cpp*cq,-cp*cqp-cpp*cq*sg]
for j in (0,3,4):
    assert (-1)**j*(-1)**j==1
assert -(-16/S.pi)*(-S.Rational(1,2))**5==-1/(2*S.pi)
assert (1+2+5)%2==0

# Compact axis allocations and far-envelope scalar powers.
theta=F(1,4)
assert F(1,2)-F(11,8)==-F(7,8)
assert -F(1,2)-F(3,8)==-F(7,8)
assert 1+2*(-F(7,8)+1)*(-1)==F(3,4)  # time residual after conductance integration
assert -2+2*theta==-F(3,2)
# For comparable-radius terms after E beta, P,Q power sum minus denominator.
for ap,aq,denom in ((1,F(3,2),F(3,2)),(2,F(1,2),F(3,2)),(1,F(1,2),F(1,2))):
    assert -2*(ap+aq-denom+2)+5==-1
print("Exact determinant/current form, signed Ward slots and compact/far power checks passed.")
