import sympy as S
from fractions import Fraction
A,w,c,e,Z,ph,C,K=S.symbols('A w c e Z ph C K')
for sig in [-1,1]:
 for t in [-1,1]:
  M=S.Matrix([[0,Z,-ph/c,0,ph/Z],[0,0,-ph/c,ph/e,0],[-1,0,-(A-w)/(2*c),0,0],[-sig,0,0,-(A-sig*w)/(2*e),0],[-t*C,K,0,0,-C*(A-t*w)/(2*Z)]])
  assert S.simplify(M.det()-A*(1-sig)*ph/(4*c*e)*(C*(A-t*w)+2*ph*K/Z))==0
print('all four weighted symbolic minors including the real split passed')
out=4/S.sqrt(S.pi); b=-16/S.sqrt(S.pi)*(S.sqrt(S.pi)/2)**2
assert S.simplify(b/out+S.pi)==0
assert S.simplify((b/out)/(-S.pi/3))==3
r=Fraction(1,10**20)
assert Fraction(16,9)*r+20000*Fraction(1,10**10)<Fraction(1,9)
assert 84*Fraction(22,7)+9+(768+4608)*4<30000
print('exact 3:1 inner ratio and explicit three-frequency bound passed')
assert S.simplify(S.beta(S.Rational(3,2),S.Rational(3,2)).rewrite(S.gamma)-S.pi/8)==0
print('weighted right-derivative split integral pi/8 passed')

