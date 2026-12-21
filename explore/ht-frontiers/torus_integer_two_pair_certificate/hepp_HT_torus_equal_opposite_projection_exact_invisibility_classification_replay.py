import sympy as s
S,T,D,E,K,X,Y,R,A,B=s.symbols('S T D E K X Y R A B',real=True)
f=(-4*D+6*S*E)/9
g=-K*K*T*T*f/12+(219*S*E-466*D)/108
assert s.factor(s.Matrix([f,g]).jacobian([D,E]).det())==160*S/81
f=S*(8*D*T+3*E*T*T+28*E)/18
g=-S*(144*D*T**3+216*D*T+54*E*T**4+9*E*T*T-1676*E)/432
assert s.factor(s.Matrix([f,g]).jacobian([D,E]).det())==16*S*S*T*(9*T*T+38)/243
# Check full source-dependent rational multiplier's numerator and denominator separately.
def link(a,b,d):
    w=s.Matrix([X,Y]); wa=w.dot(a);wb=w.dot(b)
    Ja=R+a.dot(a);Jb=R+b.dot(b)
    return d.dot(w)*(Ja*wb+Jb*wa),(Ja**2-4*wa*wa)*(Jb**2-4*wb*wb)
for a,b,d in [(s.Matrix([1,A]),s.Matrix([1,-A]),s.Matrix([0,E])),
              (s.Matrix([1,A]),s.Matrix([-1,A]),s.Matrix([D,0]))]:
    top,bot=link(a,b,d)
    assert s.expand(top.subs(Y,-Y)+top)==0
    assert s.expand(bot.subs(Y,-Y)-bot)==0
