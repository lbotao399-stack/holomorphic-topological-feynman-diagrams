import json,sys
import sympy as s
x,z,k=s.symbols('x z k')
with open(sys.argv[1]) as f: serialized=json.load(f)
assert len(serialized)==4
U=[s.Poly.from_dict({tuple(idx):s.Rational(n,d) for idx,n,d in terms},(x,z,k),domain=s.QQ) for terms in serialized]
Q,Y=s.symbols("Q Y")
xyz=(x,z,Q)
def p(a):return s.Poly(a,*xyz,domain=s.QQ)
raw=s.Poly(0,x,Y,z,Q,domain=s.QQ)
assert len(U)==4
for j,u in enumerate(U):
 kpol=s.Poly(u.as_expr(),k)
 d=kpol.degree()
 assert 0<=d<=5
 num=p(sum(coef*Q**m*(1+z)**(d-m) for (m,),coef in kpol.terms())*(1+z)**max(3-d,0))
 den=p((1+z-Q)**2*(1-z)**j*x**j*(1+z)**max(d-3,0))
 A=num.exquo(den)
 assert A*den==num
 raw+=s.Poly(A.as_expr()*(s.Rational(7,4)*Y)**j,x,Y,z,Q,domain=s.QQ)
assert not raw.is_zero and 0<=raw.degree(Y)<=3
print('raw polynomial degree',raw.degree_list(),flush=True)
with open(sys.argv[2],"x") as f:
 json.dump([[list(idx),int(c.p),int(c.q)] for idx,c in raw.terms()],f,separators=(',',':'))
