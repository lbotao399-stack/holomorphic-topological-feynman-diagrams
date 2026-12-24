import sympy as S
from itertools import combinations
a,b,ax,ay,e,l=S.symbols('a b ax ay e l')
z=S.symbols('zb zx zy zc ze zl')
G=S.Matrix([[-1,0],[-ax,0],[-ay,0],[0,-1],[1,-e],[0,-l]])
Z=S.Matrix([0,0,0,-1,0,1]); B=S.Matrix([1,0,0,0,-1,0]); C=S.Matrix([0,0,0,-1,1,0])
JJ=a*(Z*B.T-B*Z.T)+b*(Z*C.T-C*Z.T)
weighted=sum(JJ[i,j]*G[[i,j],:].det()*S.prod(z[k] for k in range(6) if k not in (i,j)) for i,j in combinations(range(6),2))
assert S.factor(weighted-z[1]*z[2]*(z[5]-l*z[3])*(a*z[4]+(a-b)*z[0]))==0
A,w=S.symbols('A w')
assert S.factor((z[5]-l*z[3]).subs({z[5]:A-l*w,z[3]:A-w})-A*(1-l))==0
shape=[S.Rational(3,2)]*4+[S.Rational(1,2)]*2
assert sum(shape)==7
for alpha,expected in [((S.Rational(3,2),S.Rational(1,2),S.Rational(1,2)),2*S.pi/3),((S.Rational(1,2),S.Rational(1,2)),S.pi),((S.Rational(3,2),S.Rational(1,2)),S.pi/2)]:
 assert S.simplify(S.prod(S.gamma(h) for h in alpha)/S.gamma(sum(alpha))-expected)==0
assert sum(shape)-1-2-2-1==1
print("exact 4-slot factorization, reflection gate, beta constants and radial power passed")
