import sympy as S
import mpmath as m
B,D,f,b,c,d,e,u,v,w=S.symbols('B D f b c d e u v w', positive=True)
J=B*D+f*(B+D)
Sigma=S.Matrix([[D+f,f],[f,B+f]])/(2*J)
l=S.Matrix([w,-v]);p=S.Matrix([w-u,u-v])
T=S.groebner([(D+f)*w-f*v-u*e,(B+f)*v-f*w-u*d,B-b-d,D-c-e],w,v,e,d,B,D,c,b,u,f)
expr=[(l.T*Sigma)[0]-u*e/(2*J),(p.T*Sigma)[0]+u*c/(2*J),(p.T*Sigma)[1]-u*b/(2*J)]
assert all(T.reduce(S.fraction(S.factor(q))[0])[1]==0 for q in expr)
assert S.simplify(12/S.pi*S.gamma(S.Rational(3,2))*S.gamma(S.Rational(5,2))/S.gamma(4))==S.Rational(3,4)
assert S.simplify(S.Rational(3,4)/9*S.Rational(9,64)/S.pi*S.Rational(3,32))==9/(8192*S.pi)
assert S.Rational(3,4)/9*3==S.Rational(1,4)
m.mp.dps=45
for h in [m.mpf('1e-5'),m.mpf('1e-10')]:
 q=2*m.quad(lambda z:m.exp(-z*z)/(m.sqrt(z*z+h*h)+z),[0,h,1,m.inf])
 assert 1 < q/m.log(1/h) < 1.15
print('Kirchhoff, beta coefficient, explicit bounds, and scalar log check pass')
