import sympy as s
A,D,E=s.symbols('A D E',real=True,nonzero=True)
B=-1/A; S=A+B;T=A-B
a=s.Matrix([1,A])
R=2*a*a.T/(1+A*A)-s.eye(2)
assert s.simplify(R*a-a)==s.zeros(2,1)
assert s.simplify(R*s.Matrix([1,B])+s.Matrix([1,B]))==s.zeros(2,1)
Dl,El=R*s.Matrix([D,E])
s1=(-4*D+6*S*E)/9
s2=(219*S*E-466*D)/108+T*(8*Dl*S+3*El*S*S+28*El)/18
assert s.factor(s2.subs(D,3*S*E/2)-8*S*E/3)==0
assert s.factor(s.Matrix([s1,s2]).jacobian([D,E]).det()+32*S/27)==0
