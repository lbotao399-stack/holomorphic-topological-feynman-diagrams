import sympy as s
from sympy.polys.rings import ring
from math import comb
x,a,b=s.symbols('x a b');K=s.QQ.frac_field(x,a,b);R,y,E=ring('y,E',K);xx,aa,bb=K.gens;sc=K.from_sympy
def jet(i,j,t):
 def mul(z,w):return R.from_dict({(k,l):h for (k,l),h in (z*w).items() if k<=i and l<=j})
 def bp(u,p):
  out=R.zero;z=R.one
  for n in range(i+j+1):
   out+=sc(s.binomial(p,n))*z;z=mul(z,u)
  return out
 k0=(aa+bb)*xx/2;kap=mul((bb*(aa+bb)+aa*y+E*y)*xx/(2*bb),bp((y-E)/(2*bb),-1))-k0
 p=s.Rational(-5,2) if t=="C" else s.Rational(-3,2)
 F=mul(bp(-E/(bb-aa),s.Rational(1,2)),bp((y-E)/(2*bb),p))
 if t=="C":F=mul(F,-(bb**2-aa**2+E*y)*xx**2/(2*bb))
 else:F=-F/2
 out=[K.zero]*4
 for l in range(i+j+1):
  z=F.get((i,j),K.zero)/sc(s.factorial(l))
  if t=="C":out[l]+=z
  else:out[l]+=(1+2*l)*z;out[l+1]+=2*k0*z
  F=mul(F,kap)
 return out
V=[K.zero]*4
for i,j,t,f in [(0,1,'C',-4*bb*bb),(1,2,'C',-s.Rational(8,3)*bb**4),(0,0,'H',s.Rational(2,3)*bb*bb)]:
 V=[a+f*b for a,b in zip(V,jet(i,j,t))]
Vs=[s.factor(v.as_expr()) for v in V]
for v in Vs:print(s.collect(s.factor(v),x))
v=Vs[0]
R0=s.factor(sum(c*s.Rational(comb(2*i,i),4**i) for (i,),c in s.Poly(v,x).terms()))
assert s.cancel(R0-(225*a**3-93*a*a*b-61*a*b*b+b**3)/(768*(a-b)))==0
print('source zero arc mean',R0)
