import sympy as S
x,r,t,p,q,c,s,k=S.symbols('x r t p q c s k')
M=S.zeros(4)
for (i,j),rate in zip([(1,2),(2,3),(3,4),(0,1),(0,2),(0,3),(0,4),(1,4)],[p,r,q,t,s*x,s*(1-x),c,1]):
 v=S.Matrix([int(j==i0)-int(i==i0) for i0 in range(1,5)])
 M+=rate*v*v.T
pol=S.Poly(M.det(),r);T=pol.nth(0);U=pol.nth(1);C,B,A=S.Poly(T,x).all_coeffs()
F=T.subs(x,0);J=T.subs(x,1)
assert S.expand(S.resultant(F,J,t)-p*q*s*(p*s*(c+1)**2+q*(p*(c*c+c*s+2*c+s)-s)))==0
w0=p*(c*q+c*s+q*s+s)/(s*(c*p+p*q+p+q))
n0=p*(c*q+c*s+q*s+s)
d0=s*(c*p+p*q+p+q)
assert S.expand(d0-n0-q*(s-p*c))==0
tu=S.solve(U,t)[0]
assert S.cancel(T.subs(t,tu).subs(x,w0))==0
assert S.cancel(T.diff(x).subs(t,tu).subs(x,w0))==0
assert S.factor(T.subs(t,tu).coeff(x,2))!=0
a,b=S.symbols('A C')
v=(k*k-1)*a-b
assert S.expand(v**2+v*b-2*a*b+2*k*a*b-(k-1)**2*a*((k+1)**2*a-b))==0
assert S.expand(v*v-4*a*b-((k+1)**2*a-b)*((k-1)**2*a-b))==0
print("positive endpoint-balanced branch allocation checked symbolically")
