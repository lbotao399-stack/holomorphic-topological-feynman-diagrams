from fractions import Fraction as F
import sympy as S
from itertools import combinations
a,C,c=S.symbols('a C c',positive=True)
T=a+C+c
sigD=S.diag(1/(2*a),1/(2*(C+c)))
sigR=S.diag(1/(2*(a+c)),1/(2*C))
v=S.Matrix([1,-1]); hd=S.Matrix([0,1]); hr=S.Matrix([-1,0])
for Sigma,q,mass,den in [(sigD,hd,S.sqrt(C/(C+c)),C+c),(sigR,hr,S.sqrt(a/(a+c)),a+c)]:
 mark=S.sqrt(2/S.pi)*(v.T*Sigma*q)[0]/S.sqrt((v.T*Sigma*v)[0])*mass
 assert S.simplify(mark/(-S.sqrt(a*C)/(S.sqrt(S.pi)*den*S.sqrt(T))))==1
def B(a,b): return S.gamma(a)*S.gamma(b)/S.gamma(a+b)
assert S.simplify(3/S.pi*B(S.Rational(3,2),3)*B(S.Rational(1,2),S.Rational(7,2)))==S.Rational(1,7)
assert S.simplify(3/S.pi*B(S.Rational(3,2),S.Rational(1,2))*S.Rational(2,7))==S.Rational(3,7)
alpha=S.symbols('alpha')
assert S.integrate((S.Rational(1,2)+alpha)**3,(alpha,0,1))==S.Rational(5,4)
assert F(1,9)*F(4,7)*F(5,4)==F(5,63)
assert F(5,63)*F(1,4)*(F(1,2)-F(1,12))==F(25,3024)
E=list(combinations(range(4),2))+[(0,4),(4,1),(6,5),(5,0),(6,0)]
for ch in ((-1,-1,1,-1,-1,1),(-1,1,-1,1,1,1)):
 chi=list(ch)+[1,1,1,1,-1]
 for v0 in range(6):
  assert S.prod(z for ab,z in zip(E,chi) if v0 in ab)==(-1)**(1+sum(p[0]==v0 for p in E))
print('exact one-ear Gaussian signs, beta amplitudes and physical parity pass')
