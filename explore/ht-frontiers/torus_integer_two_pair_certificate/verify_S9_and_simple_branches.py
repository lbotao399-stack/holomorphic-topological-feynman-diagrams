import sympy as s
t=s.symbols('t')
def eliminant(x,X,d):
 P=x*X;S=x*x+X*X;E=x*x-X*X;B4=x**4+X**4;h=1-t*t;C=S-2*t*P
 A=9*B4*C*C;B=-8*P**4*h*h
 return s.cancel(-13*t*E*(3*A*A-2*A*B-B*B)-832*t*E*h*A*A/(C*C)+d*(16*(15-13*h*S/C)*A*A+8*B*A*(3*S*C/(P*P*h)+26*t*(t*S-2*P)/C)))

x,X=s.symbols('x X')
J=eliminant(x,X,1)
q=s.Poly(J.subs({x:49,X:2}),t).primitive()[1]
for p,pattern in [(61,[9]),(41,[2,7])]:
 f=s.Poly(q,t,modulus=p)
 assert f.degree()==9 and s.gcd(f,f.diff()).degree()==0
 assert sorted(g.degree() for g,e in f.factor_list()[1])==pattern
p=11
points=[(3,5,3,1,1,1),(3,7,7,5,4,7)]
for x0,X0,t0,gx,gy,gtt in points:
 f=s.Poly(J.subs({x:x0,X:X0}),t,modulus=p)
 assert f.degree()==9
 assert s.gcd(f,f.diff()).monic()==s.Poly(t-t0,t,modulus=p)
 assert int(f.diff().diff().eval(t0))%p==gtt
 assert int(s.diff(J,x).subs({x:x0,X:X0,t:t0}))%p==gx
 assert int(s.diff(J,X).subs({x:x0,X:X0,t:t0}))%p==gy
 assert gy*gtt%p!=0
assert (points[0][3]*points[1][4]-points[0][4]*points[1][3])%p!=0
print('S9 specialization, two simple nonparallel branch points verified')
