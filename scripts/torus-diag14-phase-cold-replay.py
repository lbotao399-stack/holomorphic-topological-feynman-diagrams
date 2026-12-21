import sympy as s
v,t,x,y=s.symbols('v t x y',real=True)
z=4*s.pi
p=1-2*v
ec=s.exp(-s.I*z*v)
measure=lambda expr:s.simplify(s.integrate(s.expand(2*s.integrate(expr,(t,0,1-v)))*ec,(v,0,1)))
assert s.re(measure(1))==0
assert s.im(measure(2*p))==-4/z
assert s.im(measure(t))==-1/z
assert s.im(measure(1-t-2*v))==-1/z
assert s.re(measure(4+t-4*p*p-t*t))==-32/z**2
assert s.re(measure(5-t-4*p*p-(1-t-2*v)**2))==-36/z**2
for src,want in [(2*x,-4*s.I/3),(2*x+y,-s.I)]:
  H=-2*(-x/2+y)*src/((x*x+y*y)*(x*x+y*y+4))
  p0={x:-s.I,y:0}
  assert H.subs(p0)==s.Rational(2,3) and s.diff(H,x).subs(p0)==4*s.I/9 and s.diff(H,y).subs(p0)==want
print('eight exact phase and multiplier identities pass')
