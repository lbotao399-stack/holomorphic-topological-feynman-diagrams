import sympy as s
I=s.I;z,A,B,D,E=s.symbols('z A B D E',real=True)
a=s.Matrix([1,A]); b=s.Matrix([0,B]); d=s.Matrix([D,E]);W=s.Matrix([-I,0]);q=lambda w:w.dot(w)
G=lambda w:-2*d.dot(w)/(q(w)*(q(w)+4))
Dt=lambda c,u:c[0]-u[0]-I*z*(u-c).dot(u-c)/2
pair=lambda c,u: G(W-z*c)/Dt(c,u)+G(W-z*u)/Dt(u,c)
split=I*(pair(a,b)-pair(a,-b))
def regular(group,I0):
 return -2*sum(G(W-z*c)*I0.dot(W-z*c)/s.prod(Dt(c,u) for u in group if u!=c) for c in group)
raw=regular([a,b,-b],b)
assert s.factor(s.together(raw-split))==0
print('exact split identity verified',flush=True)
raws=[I*G(W-z*a)/Dt(a,b),I*G(W-z*b)/Dt(b,a),-I*G(W-z*a)/Dt(a,-b),-I*G(W+z*b)/Dt(-b,a)]+[-2*G(W-z*c)*a.dot(W-z*c)/s.prod(Dt(c,u) for u in [b,a,-a] if u!=c) for c in [b,a,-a]]
P=lambda c:(3+z*z*q(c))**2+4*z*z*c[0]**2
H2=-8*d.dot(W)*((3+z*z*q(a))*b.dot(W)+(3+z*z*q(b))*a.dot(W))/(P(a)*P(b)*8)
raws.append(8*z*z*H2)
def series4(x):
 n,d=s.fraction(x)
 ns=s.Poly(n,z);ds=s.Poly(d,z)
 assert ds.nth(0)!=0
 L=[]
 for j in range(5):
  L.append(s.expand((ns.nth(j)-sum(ds.nth(k)*L[j-k] for k in range(1,j+1)))/ds.nth(0)))
 return [s.expand(s.re(t)) for t in L]
rows=[series4(f) for f in raws]
zD=-(81*A**6-270*A**5*B+135*A**4*B**2+243*A**4+540*A**3*B**3-972*A**3*B-945*A**2*B**4-774*A**2*B**2+3075*A**2+594*A*B**5+1476*A*B**3+1122*A*B-135*B**6+27*B**4-669*B**2-1055)/486-(768*A*A+384*B*B+1280)/3888
zE=-(27*A**7-135*A**6*B+243*A**5*B**2+81*A**5-135*A**4*B**3-387*A**4*B-135*A**3*B**4+522*A**3*B**2-255*A**3+243*A**2*B**5-198*A**2*B**3-897*A**2*B-135*A*B**6-27*A*B**4+327*A*B**2+971*A+27*B**7+9*B**5+9*B**3+27*B)/162

actual=s.expand(sum(r[4] for r in rows))
expect=s.expand(zD*D+zE*E)
assert actual==expect
assert all(s.expand(sum(r[k] for r in rows))==0 for k in [0,1,3])
print('zero-repeated two-center generator matches the independently computed complete S4 C2 polynomial exactly',flush=True)
