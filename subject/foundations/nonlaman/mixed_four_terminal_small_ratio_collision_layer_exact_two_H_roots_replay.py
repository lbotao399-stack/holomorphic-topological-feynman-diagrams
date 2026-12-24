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


h,y=s.symbols('h y')

X=s.symbols('X')

z,Vv=s.symbols('z v')
R=[]
for j,w in enumerate(V):
 U=s.factor(s.cancel((1-t)*w.subs(r,1-x)*(2/(1+bs))**j))
 T=s.factor(U.subs({bs:1+h,t:1-h*y,x:1-h*X}))
 R.append(s.factor(s.limit(T/h**j,h,0).subs(X,(1+y)*z/2)*(2/(1+y))**j))
print("scaled weights",R)
Pz=z*(1+z)
op=lambda q:s.cancel(Pz*s.diff(q,z)+(s.diff(Pz,z)/2-Vv*Pz)*q)
R0=s.factor((1+z)*sum(R[j]*Vv**j for j in range(4)))
print("raw",s.factor(R0))
q=1/(1+z)
lead=s.cancel((1+z)*R0).subs(z,-1)/s.cancel((1+z)*op(q)).subs(z,-1)
R0=s.Poly(s.cancel(R0-lead*op(q)),z)
for j in range(R0.degree(),1,-1):
 o=s.Poly(op(z**(j-2)),z)
 R0=s.Poly(s.cancel((R0-R0.nth(j)/o.nth(j)*o).as_expr()),z)
print('reduced',s.factor(R0.nth(0)),s.factor(R0.nth(1)))

aa,cc=[s.factor(R0.nth(i).subs(y,1)) for i in [0,1]]
assert s.expand(aa+(Vv+2)*(Vv**2-3*Vv+1)/12)==0
assert s.expand(cc-Vv*(4+Vv-Vv**2)/12)==0
d0=s.symbols('d0')
for j,v in enumerate(V):
 w=s.cancel((1-t)*v.subs(r,1-x)*(2/(1+bs))**j/(x**j))
 cand=s.factor(w.subs({bs:1+h,t:1-h,x:1-d0}))
 a,b=s.fraction(cand)
 assert s.factor(b.subs({d0:1,h:s.Rational(1,20)}))!=0
 ap=s.Poly(a/h,h,d0) if j<3 else s.Poly(a/h**3,h,d0)
 orders=min(sum(m) for m,c in ap.terms())
 assert orders==[1,2,2,0][j]
 if j==0:
  assert s.expand(sum(c*h**m[0]*d0**m[1] for m,c in ap.terms() if sum(m)==orders)+32*(2*d0+3*h))==0
 if j==3:assert s.factor(cand+h**3*(1-d0)**2/12)==0


print("exact small-ratio layer reduction and uniform collar orders passed")
