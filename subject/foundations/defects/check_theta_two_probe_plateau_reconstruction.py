import sympy as S
from fractions import Fraction as F
a,b,c,d,e=S.symbols('a b c d epsilon',nonzero=True)
B=S.Matrix([[a,b],[c,d]])
def amp(x,y): return (x.T*B*y)[0]
def column(prefix): return S.Matrix(S.symbols(prefix+'1 '+prefix+'2'))
h,g,p,q=[column(z) for z in ('h','g','p','q')]
H=(q+e*h)/(1+e)
yp=amp(H,(p+g)/2)
ym=amp(H,(p-g)/2) # constant complement is null
assert S.simplify((1+e)*(yp+ym)-amp(q,p)-e*amp(h,p))==0
assert S.simplify((1+e)*(yp-ym)-amp(q,g)-e*amp(h,g))==0
assert (F(1,2)+F(1,2))/2==(F(1,2)+1-F(1,2))/2==F(1,2)
assert 32*9**3*4*4//2==186624
s,x=S.symbols('s x',positive=True)
for z in (S.Rational(1,2),S.Rational(2,3)):
 G=S.integrate(x**z*S.exp(-4*x*x/s),(x,0,S.oo))*8/S.sqrt(S.pi*s)
 C=2**(1-z)*S.gamma((z+1)/2)*s**(z/2)/S.sqrt(S.pi)
 assert S.simplify(G-C)==0
print('probe algebra, origin normalization, compact plateau bound and real Gaussian moment pass')
