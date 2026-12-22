
import re,json,sympy as P,sys
import hashlib
f=open(sys.argv[1]).read()
assert hashlib.sha256(f.encode()).hexdigest()=='f4cc83763ca8d5dae11f86e8370c02f803ff8eb0b0a8cf563ffb606bb63a7761'
j=json.loads(re.search(r'const input=(\{.*?\});',f).group(1))
C=P.Matrix(j['C']); I=j['I']; E=0;J=14;active=[2,3,7,12]; th=P.symbols('t')
Z=P.Matrix.hstack(*C[:,E].T.nullspace())
F=P.zeros(8)
for i in range(17):
 if i in [E,J]: continue
 wt=-1 if i in active else (1000 if i in I or i==16 else 1)
 F+=wt*C[:,i]*C[:,i].T
A=Z.T*F*Z; u=Z.T*C[:,J]; W=Z.T*C[:,active]

from sympy import factor
Sig=P.diag(1,-1,1,-1)
def reduced(A,W,u):
 S=W.T*A.inv()*W; K=S.inv(); V=W.T*A.inv()*u
 I=K*V
 d=(u.T*A.inv()*u)[0]-(V.T*K*V)[0]
 return K,I,P.factor(d),P.factor(A.det()/K.det())

W0=C[:,active];u0=C[:,J];E0=C[:,E]
XX=W0.row_join(E0)
p=XX.gauss_jordan_solve(u0)[0]
K5=(XX.T*F.inv()*XX).inv()
T=P.diag(1,-1,1,-1,1)
print('p',T*p)

from fractions import Fraction
from itertools import permutations
K5=T*K5*T;D=K5[:4,:4]
lam={(i,j):P.factor(D[i,j]**2/(D[i,i]*D[j,j])) for i in range(4) for j in range(i+1,4)}
assert len(set(lam.values()))==6


from itertools import combinations
u=P.symbols('u0:4')
def tree(E):
 seen={0}
 while True:
  out=seen|{b for a,b in E if a in seen}|{a for a,b in E if b in seen}
  if out==seen:return len(seen)==4
  seen=out
ed=list(combinations(range(4),2))
S=P.expand(sum(P.prod(D[i,j]*u[i]*u[j] for i,j in E) for E in combinations(ed,3) if tree(E))/P.prod(u))

z,w=P.symbols('z w')
u0=P.Matrix([1,z,w,w])
A=P.Poly(S.subs({u[i]:u0[i] for i in range(4)}),z)
B=P.Poly((u0.T*D*u0)[0],z)
L=P.Poly((u0.T*K5[:4,4])[0],z)

a,b,c=A.all_coeffs()
rho=P.cancel(b*b/(a*c))
j=P.cancel(256*(rho-3)**3/(rho-4))

aa=P.Poly(a,w,domain=P.QQ);bb=P.Poly(b,w,domain=P.QQ);cc=P.Poly(c,w,domain=P.QQ)
D=P.Poly(b*b-4*a*c,w,domain=P.QQ)
c4=P.Poly(b*b-3*a*c,w,domain=P.QQ)
assert (aa.degree(),bb.degree(),cc.degree(),D.degree(),c4.degree())==(0,1,2,2,2)
assert cc.discriminant()!=0 and D.discriminant()!=0 and cc.gcd(D).degree()==0
assert cc.gcd(c4).degree()==0 and D.gcd(c4).degree()==0
assert min(cc.all_coeffs())>0 and min(D.all_coeffs())>0

assert cc.discriminant()>0 and D.discriminant()>0
ci=[(-4008,8017,-4007,8015),(-573,1720,-572,1717)]
di=[(-1719,1717,-860,859),(-1203,1205,-1804,1807)]
for q,ints in ((cc,ci),(D,di)):
 assert all(q.count_roots(P.Rational(a,b),P.Rational(c,d))==1 for a,b,c,d in ints)
assert c4.LC()!=0 and aa.LC()*cc.LC()!=0 and D.LC()!=0
print('PASS four distinct negative finite compact degeneration points and nondegenerate quadratic-twist limit')

m=-P.Rational(1,3)
def cp(expr): return P.Poly(expr,w,domain=P.QQ)
assert cc.count_roots(m,0)==1
for f0 in [D.as_expr(),B.discriminant(),A.resultant(B),A.resultant(L),B.resultant(L),B.eval(0),L.eval(0)]:
 assert cp(f0).count_roots(m,0)==0
assert cp(B.eval(0)).discriminant()<0 and B.eval(0).subs(w,0)>0
assert all(v.subs(w,m)>0 for v in [b,L.eval(0)])
assert all(cp(v).LC()>0 for v in [b,L.eval(0)])
assert P.rem(B.all_coeffs()[1],12040039010*w+4011009003,w)==0
assert P.cancel(B.all_coeffs()[1]/(12040039010*w+4011009003))>0
assert P.rem(c,12040039010*w+4011009003,w)==0
assert cc.eval(-P.Rational(4011009003,12040039010))==0
assert m< -P.Rational(4011009003,12040039010)<0
print('PASS first negative compact degeneration is a puncture-free endpoint collision; physical positive ray remains clear until it')

rL=cp(A.resultant(L))
low,high=P.Rational(534,133),P.Rational(799,199)
assert rL.count_roots(low,high)==1 and rL.gcd(rL.diff()).degree()==0
for g in [cc,D,cp(B.discriminant()),cp(A.resultant(B)),cp(B.resultant(L)),cp(L.eval(0)),cp(B.eval(0))]:
 assert g.count_roots(low,high)==0
print('PASS simple isolated positive collision of exactly one L pole-coordinate with one nonzero simple P branch root')

# Order the Q-double guard and the first positive Ψ,Q collision with disjoint exact rational isolators.
h=cp(B.discriminant()); g=cp(A.resultant(B))
lD,uD=P.Rational(1614332,594239),P.Rational(82507,30371)
lG,uG=P.Rational(465467,171339),P.Rational(320132,117841)
v=P.Rational(2717,1000)
assert 0<lD<uD<lG<uG<v
assert h.count_roots(0,v)==h.count_roots(lD,uD)==1 and h.gcd(h.diff()).degree()==0
assert g.count_roots(0,v)==g.count_roots(lG,uG)==1 and g.gcd(g.diff()).degree()==0
assert g.gcd(h).degree()==0
for f0 in [B.resultant(L),A.resultant(L),B.eval(0),L.eval(0)]:
 assert cp(f0).count_roots(-P.Rational(1,3),v)==0
xQ=P.cancel(-B.nth(1)/(2*B.nth(2)))
AatVertex=cp(P.cancel(A.eval(xQ)))
assert AatVertex.count_roots(lD,uD)==0 and AatVertex.eval(lD)<0
slo,shi=-P.Rational(9145,1000),-P.Rational(9144,1000)
assert A.eval(slo).subs(w,v)<0<A.eval(shi).subs(w,v)
assert B.eval(slo).subs(w,v)<0 and B.eval(shi).subs(w,v)<0
print('PASS both Q roots start left of beta, then straddle beta after exactly one simple collision before 2.717')

i0=P.Rational(-1,2);i1=P.Rational(41,10)
assert cc.count_roots(i0,0)==2
assert D.count_roots(i0,i1)==0
assert h.count_roots(i0,i1)==1
assert g.count_roots(i0,i1)==1
assert rL.count_roots(i0,i1)==rL.count_roots(low,high)==1
for expr in [B.resultant(L),L.eval(0),B.eval(0)]:
 assert cp(expr).count_roots(i0,i1)==0
w2=-P.Rational(16068094046007,32140198095010)
w1=-P.Rational(4011009003,12040039010)
assert i0<w2<w1<0 and cc.eval(w2)==cc.eval(w1)==0
assert b.subs(w,w2)<0<b.subs(w,w1)
assert L.nth(0).subs(w,w2)>0 and L.nth(1)>0
assert g.gcd(rL).degree()==0
# Physical I2 local collisions distinct; punctures Q are complex conjugates between both c nodes.
assert h.eval((w2+w1)/2)<0
print('PASS second puncture-free c node collides the other branch; first L guard crosses α from the left')

zeta=P.symbols("zeta")
for poly in (A,L,B):
 shifted=P.Poly(poly.as_expr().subs(w,zeta+w1),z,zeta,domain=P.QQ)
 assert all(c>0 for c in shifted.coeffs())
 assert shifted.degree(zeta) in (1,2)
 for zz in range(shifted.degree(z)+1):
  row=P.Poly(shifted.as_expr().coeff(z,zz),zeta,domain=P.QQ)
  assert all(c>0 for c in row.coeffs())
print("PASS Ψ,L,Q have coefficientwise nonnegative shifts at exact first node")

for poly in (A,L,B):
 shifted=P.Poly(poly.as_expr().subs(w,zeta+w1),z,zeta,domain=P.QQ)
 assert shifted.coeff_monomial(zeta)>0
 assert shifted.coeff_monomial(z**poly.degree())>0
print("PASS strict linear term at finite T and positive leading constant at T-infinity; no nonzero imaginary shift zeros")
