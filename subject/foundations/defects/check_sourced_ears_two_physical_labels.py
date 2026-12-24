import sympy as S
from itertools import product
def labels(a,b,g): return (-a*b,a*g,-b*g,a,b,g)
assert labels(-1,-1,1)==(-1,-1,1,-1,-1,1)
assert labels(1,1,1)==(-1,1,-1,1,1,1)
# Exact finite quotient projected by the passive swap.
values={}
P,Q,E=S.symbols('P Q E')
for s in product((-1,1),repeat=3):
 values[s]={(1,1,1):0,(1,1,-1):0,(-1,-1,-1):0,(-1,-1,1):E,(-1,1,-1):Q,(1,-1,-1):-Q,(-1,1,1):P,(1,-1,1):P}[s]
for a in [-1,1]:
 chi=(a,a,1)
 out=sum(S.prod(c for c,z in zip(chi,s) if z==-1)*v for s,v in values.items())
 assert S.expand(out-E-2*a*P)==0
a,b,c,d,e,f,v,x,y=S.symbols('a b c d e f v x y',positive=True)
A=a+d+e; E1=c+e+f
H=S.Matrix([[A,-e],[-e,E1]])
K=H.det()
u,w=v*H.inv()*S.Matrix([d,f])
mu=H.inv()*S.Matrix([-a*x+d*y,c*x+f*y])
l=(v-w)*x+w*y-v*mu[1]
r=(v-w)*mu[0]+(w-u)*y+(u-v)*mu[1]
assert S.cancel(l-2*a*e*v*x/K)==0
assert S.cancel(r+2*a*c*v*x/K)==0
Sig=H.inv()/2
cov=(S.Matrix([[0,-v]])*Sig*S.Matrix([v-w,u-v]))[0]
assert S.cancel(cov+l*r-a*v*v/(2*K)*(1-8*a*e*c*x*x/K))==0
q,lam,co=S.symbols('q lambda c',positive=True)
assert S.simplify(q/S.sqrt(S.pi)*S.gamma(S.Rational(1,2))/(lam+q*q)**S.Rational(1,2)-q/S.sqrt(lam+q*q))==0
print('physical pair, passive character cancellation, Schur moment and Laplace normalization pass')
