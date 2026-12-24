from fractions import Fraction as F
import sympy as S
E,Bu,Bv,M,es,ed=S.symbols('epsilon beta_u beta_v M e_s e_d',positive=True)
dh=(1+E)*es/(E*Bu)
b1=((1+E)*ed+E*M*dh)/(Bv-E*M)
b2=(1+E)*(ed+M*es/Bu)/(Bv-E*M)
assert S.simplify(b1-b2)==0
x,a=S.symbols('xi shift',real=True)
j=S.I*x/(1+S.I*x)
assert S.limit((S.exp(S.I*x*a)-1)/j,x,0)==a
eps=F(1,10); h=[F(1,4),F(2,3)];g=[F(1,3),F(2,5)]
u=[F(2),F(3)];v=[F(3),F(4)]
ns=[F(2,1000),F(-1,1000)];nd=[F(-1,1000),F(3,1000)]
hp=[max(F(0),min(F(1),h[i]+(1+eps)*ns[i]/(eps*u[i]))) for i in range(2)]
gp=[((v[i]+eps*h[i])*g[i]+(1+eps)*nd[i])/(v[i]+eps*hp[i]) for i in range(2)]
norm=lambda v:max(abs(x) for x in v)
assert norm([hp[i]-h[i] for i in range(2)])<=(1+eps)*norm(ns)/(eps*min(u))
assert norm([gp[i]-g[i] for i in range(2)])<=(1+eps)*(norm(nd)+norm(ns)/min(u))/(min(v)-eps)
print('mixing-loss cancellation, exact low-frequency division and synthetic fit bounds pass')
