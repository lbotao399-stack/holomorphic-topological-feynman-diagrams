import sympy as q
a,b,v,alpha,beta,rho=q.symbols("a b v alpha beta rho",positive=True)
C=q.Matrix([[a+alpha**2*v,alpha*beta*v,alpha*v],
            [alpha*beta*v,b+beta**2*v,beta*v],
            [alpha*v,beta*v,v]])
d=q.Matrix([1,-1,0]); e=q.Matrix([0,0,1])
w=C*d; chi=(d.T*w)[0]
Cb=C-(1-rho)*(w*w.T)/chi
def prod(u,v):return (u.T*Cb*v)[0]
def moment(l):
    Aq=q.Matrix([prod(e,l),0,-(Cb*l)[0]])
    Bq=q.Matrix([0,prod(e,l),-(Cb*l)[1]])
    return q.factor(8*(prod(d,d)*prod(Aq,Bq)+2*prod(d,Aq)*prod(d,Bq)))
D=moment(d)
assert q.simplify(D+8*rho**3*chi*a*b*v)==0
intd=q.integrate(D/(2*chi*q.sqrt(rho)),(rho,0,1))
assert q.simplify(intd+8*a*b*v/7)==0
E=moment(e)
x=a+b
expr=8*a*b*v**2*rho**2*((1-rho)*(1+x*(1-rho)/(rho*chi))-2)
assert q.simplify(E-expr)==0
inte=q.simplify(q.integrate(expr/(2*chi*q.sqrt(rho)),(rho,0,1))/(a*b*v))
expect=-q.Rational(32,15)*v/chi-q.Rational(64,105)*v**2*(alpha-beta)**2/chi**2
assert q.simplify(inte-expect)==0
i=q.I; pi=q.pi
o=-i*pi**q.Rational(11,2)/128
ear=16*pi**2
sch=16*pi
beta_mass=2*pi/3
raw=q.simplify(o*ear*sch*(-q.Rational(1,7))*beta_mass)
assert raw==4*i*pi**q.Rational(19,2)/21
print("Wick and rank-one w integration: exact PASS")
print("Taylor jet normalized coefficient:",q.simplify(raw/(i*pi**q.Rational(19,2))))
print("source coefficient lambda_0 lambda_1 lambda_4^2:",q.simplify(raw/(2*i*pi**q.Rational(19,2))))
print("delta-squared kernel simplifies to negative sum with coefficients -32/15, -64/105")

import random
rng=random.Random(576)
l=q.Matrix([1,1,-1])
for i in range(8):
 vals={a:q.Rational(rng.randrange(1,9),10),b:q.Rational(rng.randrange(1,9),10),v:q.Rational(rng.randrange(1,9),10),alpha:q.Rational(rng.randrange(1,9),10),beta:q.Rational(rng.randrange(1,9),10)}
 Cn=Cb.subs(vals)
 def dot(u,v):return (u.T*Cn*v)[0]
 A=q.Matrix([dot(e,l),0,-(Cn*l)[0]])
 B=q.Matrix([0,dot(e,l),-(Cn*l)[1]])
 W=q.expand(8*(dot(d,d)*dot(A,B)+2*dot(d,A)*dot(d,B)))
 pref=(2*chi*a*b*v).subs(vals)
 val=sum(c/(k[0]+q.Rational(1,2)) for k,c in q.Poly(W,rho).terms())/pref
 ch=chi.subs(vals);vv=v.subs(vals);ga=alpha.subs(vals);gb=beta.subs(vals)
 Cll=(l.T*C*l)[0].subs(vals);ww=(l.T*C*d)[0].subs(vals)
 expr=q.Rational(8,3)*Cll/ch-q.Rational(64,105)*ww**2/ch**2-q.Rational(24,5)*vv*(2*ga-1)*(2*gb-1)/ch
 assert q.simplify(expr-val)==0
print("8 exact independent l-squared covariance checks passed")
