import sympy as S
from itertools import combinations
from math import exp,sqrt,erf,erfc,pi
from scipy.integrate import quad
B=lambda a,b:S.gamma(a)*S.gamma(b)/S.gamma(a+b)
r=S.Rational
# Low endpoint m=0 is not part of the posted m>=1 range; verify orientation and q-first beta independently.
G=S.Matrix([[-1,0,0],[0,-1,0],[1,-1,0],[0,0,-1],[0,1,-1]])
C=S.Matrix([[0,-1,0,1,1],[1,-1,1,0,0]])
I=[2,4]
assert G.row_join(S.eye(5)[:,I]).det()/C[:,I].det()==-1
P,Q=S.symbols('P Q')
N=Q*(P+1)+P
T=sum(v*B(2+j,r(3,2)-j)*B(i+j,2-i) for (i,j),v in S.Poly(N,P,Q).terms())
assert S.simplify(T)==r(4,3)
assert S.simplify(S.pi*T/4)==S.pi/3
# General paired-return signs by independent incidence determinants.
for k in [0,2,4,6,8]:
 if k:
  G=S.zeros(2*k,k); C=S.zeros(k,2*k)
  for i in range(k):
   G[2*i,i]=-1;G[2*i+1,i]=1;C[i,2*i]=C[i,2*i+1]=1
  I=list(range(1,2*k,2))
  assert G.row_join(S.eye(2*k)[:,I]).det()/C[:,I].det()==(-1)**(k//2)
for b in [0,.25,1,2,4]:
 w=.5*exp(-b)+sqrt(pi)*erf(sqrt(b))/(4*sqrt(b))-.5*sqrt(pi*b)*erfc(sqrt(b)) if b else 1.
 v=.5*(quad(lambda x:exp(-b*x*x),0,1)[0]+quad(lambda x:exp(-b*x*x)/x**2,1,float('inf'))[0])
 assert abs(w-v)<1e-12
 print('ordinary Gaussian beta',b,'strict broad return weight',w)
s=sum(r(1,3*(5-len(Ss))) for k in [0,2,4] for Ss in combinations(range(4),k))
assert s==r(16,15)
print('rank2 endpoint sign, even returned-block orientations, broad Gaussian and rank6 limit passed')
