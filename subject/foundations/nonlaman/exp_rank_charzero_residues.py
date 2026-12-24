import sympy as s
from sympy.polys.fields import field
x,k=s.symbols('x k'); prime=1013; H=16; K=s.QQ.frac_field(k)
def p(a):return s.Poly(a,x,domain=K)
half=s.Rational(1,2)
gs=[k-b-c+(H+b*c)*x-k*H*x*x for b,c in [(2,3),(1,3),(1,2)]]
F=p(s.prod(gs)); S=p(H*x*x-1); S2=S*S
Fp=F.diff(); Sp=S.diff()
def inv(a,b):
 u,v,g=s.gcdex(a,b)
 assert g.degree()==0,(u,v,g)
 return u.mul_ground(1/g.rep.nth(0))
def conn(der):
 ft=p(s.diff(s.prod(gs),k) if der=='k' else sum((x-k*x*x)*s.prod(gs[:i]+gs[i+1:]) for i in range(3)))
 st=p(0 if der=='k' else x*x)
 print('gcd', s.gcd(S2,F),s.gcd(Fp,F),s.gcd(F*Sp,S),flush=True); i=inv(S2,F)*inv(Fp,F); j=inv(F*Sp,S)
 R=[]
 for n in range(7):
  b=p(x**n)*S2 if n<5 else p(x**(n-5))*S
  bt=2*p(x**n)*S*st if n<5 else p(x**(n-5))*st
  z=F*(bt-2*b.exquo(S)*st)-half*b*ft
  u=-2*(z*i).rem(F)
  z=(z-(u.diff()*F-half*u*Fp)*S2).exquo(F)
  v=-(z*j).rem(S)
  z=(z-((v.diff()*F+half*v*Fp)*S-v*F*Sp)).exquo(S)
  q,r=z.div(S)
  R.append([q.rep.nth(i) for i in range(5)]+[r.rep.nth(i) for i in (0,1)])
 return R
r=k; T=[(H+b*c)**2+4*k*H*(k-b-c) for b,c in [(2,3),(1,3),(1,2)]]
for der in ['k']:
 A=conn(der)
 l=s.Poly(1,k)
 for row in A:
  for a in row: l=s.lcm(l,s.Poly(a.denom.as_expr(),k))
 print('denominator',der,l.monic().factor_list(), flush=True)
 val=lambda p:min(m[0] for m,c in p.terms()) 
 print('zero valuation',[[val(a.numer)-val(a.denom) if a else 100 for a in row] for row in A],flush=True)
 print('infinity growth',der,[[a.numer.degree()-a.denom.degree() if a else -100 for a in row] for row in A],flush=True)

 if der=='k':
  for U,e in l.monic().factor_list()[1]:
   # Logarithmic row frame at this root.
   Z=[0,0,0,0,1,0,0] if U.as_expr()==k else [0]*7
   rows=[]
   for i,row in enumerate(A):
    rr=[]
    for j,a in enumerate(row):
     aa=s.cancel(a.as_expr()*k**(Z[i]-Z[j])+(s.Rational(2*Z[i]-1,2)/k if i==j else 0))
     n,d=s.fraction(s.cancel(aa*U.as_expr()))
     n,d=s.Poly(n,k,domain=s.QQ),s.Poly(d,k,domain=s.QQ)
     B=(n*inv(d,U)).rem(U)*U.diff()
     rr.append(B.rem(U).as_expr())
    rows.append(rr)
   R=s.Matrix(rows); cp=R.charpoly()
   print('residue',U.as_expr(),[s.rem(b,U.as_expr(),k) for b in cp.all_coeffs()],flush=True)
  Z=[0,0,0,0,0,-1,-1]
  R=s.Matrix([[-s.limit(k**(1+Z[i]-Z[j])*a.as_expr(),k,s.oo)-(Z[i]-s.Rational(1,2) if i==j else 0) for j,a in enumerate(row)] for i,row in enumerate(A)])
  print('infinity residue',s.factor(R.charpoly().as_expr()),flush=True)

