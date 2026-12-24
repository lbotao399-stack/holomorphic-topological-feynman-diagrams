import sympy as S
T,a,V,M=B0=S.symbols('T a V M',positive=True)
g,gp,gpp=S.symbols('g gp gpp')
B=M*M+V
J=g+2*M*gp
JP=3*gp+2*M*gpp
S4=S.expand(-((S.Rational(3,2)*B-S.Rational(5,2)*M*M)*g+M*V*gp)+((-B/2-S.Rational(3,2)*M*M)*J+M*V*JP)/3)
assert S.simplify(S4-((M*M-5*V)*g-M*(4*M*M+V)*gp+2*M*M*V*gpp)/3)==0
p=(-60*T**2*V*a**2-150*T**2*V*a-180*T**2*V+48*T**2*a**3+54*T**2*a**2-135*T**2*a-450*T**2-24*T*V*a-30*T*V+16*T*a**2-4*T*a-45*T-12*V-6)/(24*T**2)
q=-(-30*T**5*V*a+180*T**5*V+36*T**5*a*a-315*T**5*a+450*T**5-36*T**4*V*a+210*T**4*V+40*T**4*a*a-356*T**4*a+495*T**4-24*T**3*V*a+132*T**3*V+16*T**3*a*a-200*T**3*a+276*T**3-16*T**2*V*a+72*T**2*V+32*T**2*a*a-112*T**2*a+96*T**2+16*T*V-48*T*a+48*T+16)/(24*T**S.Rational(11,2))
assert S.simplify(p.subs({a:3,V:3+2*T})/S.sqrt(T)+(780*T**3+929*T*T+81*T+14)/(8*T**S.Rational(5,2)))==0
assert S.simplify(q.subs({a:3,V:3+2*T})+(180*T**6+303*T**5+213*T**4+48*T**3+152*T*T-48*T+16)/(24*T**S.Rational(11,2)))==0
assert S.discriminant(152*T*T-48*T+16,T)<0
print("Integer-ladder kernels and strict pointwise sign polynomials checked.")
