import sympy as S
from fractions import Fraction as F
r=S.Rational
x,y,l=S.symbols('x y l',positive=True)
P,Q,j=S.symbols('P Q j',positive=True); D=P*Q+j*(P+Q)
u=((Q+j)*l-r(3,2)*j)/D; w=(j*l-r(3,2)*(P+j))/D
for f,t in [(u*w,((Q-j/2)*(-3*P/2-j/2)+(Q+j)*j/6)/D**2),
            (w*w,((-3*P/2-j/2)**2+j*j/6)/D**2)]:
 assert S.factor(f.subs(l,1)+S.diff(f,l,2)/12-t)==0
a=(y-x/2)*(x-r(3,2))+(y+x)*x/6;b=(x-r(3,2))**2+x*x/6
beta=x*(1-x)
assert S.factor(b*x**3-a*x*x-x*x*(9-7*x)*(y+beta)/6)==0
assert S.factor(3*b*x/2-a/2-((9-7*x)*y+x*(21*x*x-52*x+36))/12)==0
G=S.gamma; B=lambda a,b:G(a)*G(b)/G(a+b)
inte=S.sqrt(S.pi)*(G(r(5,2))*B(3,r(3,2))*r(13,36)+G(r(3,2))/12*(B(4,r(1,2))*r(10,3)+B(3,r(3,2))*17))
assert S.simplify(inte-29*S.pi/105)==0
assert S.simplify(-4*S.pi*inte/3+116*S.pi**2/315)==0
assert F(9,192*81)>F(1,2000)
assert F(2,10**10)<F(1,2000)
print('exact a3 hol second moments, Beta sign, tail coefficient and explicit near-node stability passed')
