import sympy as s
from sympy.polys.rings import ring
r,Tau,bs=s.symbols('r tau b');K=s.QQ.frac_field(r,Tau,bs);R,y,E=ring('y,E',K)
rr=K.gens[0];sc=K.convert
a=K.one;b=K.gens[2];c=1/K.gens[1];P=1+sc((a+b)/(c-a))*rr;k0=sc((a+b)/2)*(1-rr)
def jet(i,j,sg):
 def mul(z,w):return R.from_dict({(a,b):h for (a,b),h in (z*w).items() if a<=i and b<=j})
 def bp(u,p):
  out=R.zero;z=R.one
  for n in range(i+j+1):
   out+=sc(s.binomial(p,n))*z;z=mul(z,u)
  return out
 kap=mul((b*(a+b)+a*y+E*y)*(1-rr)/(2*b),bp((y-E)/(2*b),-1))-k0
 q=s.Rational(-5,2) if sg=="C" else s.Rational(-3,2)
 F=mul(bp(-y*rr/(c-b),s.Rational(1,2)),bp((-E/(b-a)+E*y*rr/((b-a)*(c-a)))/P,s.Rational(1,2)))
 F=mul(F,bp((y-E)/(2*b),q))
 if sg=="C":F=mul(F,-(b*b-a*a+E*y)*(1-rr)**2/(2*b))
 else:F=-F/2
 out=[K.zero]*(i+j+2)
 for l in range(i+j+1):
  z=F.get((i,j),K.zero)/sc(s.factorial(l))
  if sg=="C":out[l]+=z
  else:out[l]+=(1+2*l)*z;out[l+1]+=2*k0*z
  F=mul(F,kap)
 return out
def coeffs(n):
 ts=[]
 for j,cf in [(n,-s.Rational(4*n*n+8*n+3,3)), (n+1,-(4+s.Rational(8,3)*n)*b*b*(n+1)), (n+2,-s.Rational(4,3)*b**4*(n+1)*(n+2))]:
  if j>0:ts.append((j-1,j,'C',cf))
 ts.append((n,n,'H',s.Rational(2,3)*b*b))
 if n>0:ts.append((n-1,n-1,'H',s.Rational(2,3)))
 V=[K.zero]*(2*n+5)
 for i,j,t,af in ts:
  for l,z in enumerate(jet(i,j,t)):V[l]+=sc(af)*z
 assert not V[-1]
 return [s.factor(x.as_expr()) for x in V[:-1]]






x,t=s.symbols('x t');V=[s.factor(v.subs(Tau,t/bs)) for v in coeffs(0)]

U=[s.factor(s.cancel((1-t)*z.subs(r,1-x)).subs(t,1)) for z in V]
print(U)
V3=s.factor(V[3].subs(r,1-x))
print('V3',V3)

Z=[s.factor(s.cancel((1-t)*v.subs(r,1-x)*(2/(1+bs))**j/x**j)) for j,v in enumerate(V)]
print([s.factor(v.subs(x,0)) for v in Z])
print([s.factor(s.diff(v,x).subs(x,0)) for v in Z])

co=[s.factor(s.limit((-2/(1+bs))**j*u/x**(j+2),x,0)) for j,u in enumerate(U)]
print(co)
print(s.factor(sum(v*w for v,w in zip(co,[s.Rational(1,2),s.Rational(5,4),s.Rational(35,8),0]))))

p=bs**2-1
assert all(s.factor(u.subs(x,1))==0 for u in U)
assert U[3]==0
assert s.factor(s.diff(U[2],x).subs(x,1)-(bs-1)*(bs+1)**3/48)==0
assert s.factor(V3 + x**5*(bs-1)**2*(bs+1)**3/96)==0
zn=[s.factor((-1)**j*e) for j,e in enumerate(Z)]
assert [s.factor(e.subs(x,0)) for e in zn]==[bs**2*(t-1)/3,-2*bs**2*(t-1)/3,0,0]
assert all(s.factor(s.diff(e,x).subs(x,0))==0 for e in zn)
assert s.factor(sum(v*w for v,w in zip(co,[s.Rational(1,2),s.Rational(5,4),s.Rational(35,8),0]))-p/96)==0
print("general collision H endpoint signs and negative-phase next term passed")
