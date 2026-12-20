from sympy import *
from sympy.polys.matrices import DomainMatrix
x=symbols('x');K=QQ.frac_field(x);X=K.gens[0]
p0=3*(2*X**3+5*X**2+24*X-72);p1=12*X*(2*X**3-3*X**2-9*X+12);p2=4*X**2*(X-3)*(X-1)*(2*X-3)
rows=[(K.one,K.zero)]
for j in range(1,12):
 a,b=rows[-1]
 rows.append((a.diff(X)-b*p0/p2,b.diff(X)+a-b*p1/p2))
def box(d,N,e):
 ds=[K.to_sympy(v) for i in range(N) for v in rows[i]]
 den=lcm([fraction(s)[1] for s in ds]); print('box',d,N,e,flush=True)
 U=[tuple(Poly((K.from_sympy(den)*v).as_expr(),x,domain=QQ) for v in r) for r in rows[:N]]
 cols=[(j,k) for j in range(1,N+1) for k in range(d+1) if (j+k)%2==e]
 coef={}
 for i,(j,k) in enumerate(cols):
  for g in range(2):
   for (mon,),c in U[j-1][g].terms():
    coef.setdefault((g,mon+k),{})[i]=QQ.from_sympy(c)
 M=DomainMatrix({i:v for i,v in enumerate(coef.values())},(len(coef),len(cols)),QQ)
 B=M.nullspace().to_Matrix(); print('NULL',B.rows,flush=True)
 def rows0(n):
  W=[Matrix([[1,0,0]]),Matrix([[0,1,0]]),Matrix([[0,0,1]])]
  for i in range(n-2):W.append(((36*i+90)*W[i]-(36*i+126)*W[i+1]+(11*i+Rational(103,2))*W[i+2])/(i+6))
  return W
 M0=rows0(2*(5*(N+3)+N+3))
 R=[S.One]
 for n in range(len(M0)//2-1): R.append(R[-1]*(n+2)*(n+Rational(5,2))/((n+1)*(n+Rational(3,2))*(n+Rational(5,4))*(n+Rational(7,4)))/16)
 G=[]
 for l in range(5*(N+3)):
  vec=[]
  for j,k in cols:
   n=(2*l+e-j+k)//2
   vec.append(M0[2*n]*R[n]*(-1)**j*rf(2*l+e+1,k) if n>=0 else zeros(1,3))
  G.extend(Matrix.vstack(*vec).T.tolist())
 H=Matrix(G)*B.T
 E=DomainMatrix.from_Matrix(H).convert_to(QQ).nullspace().to_Matrix()
 print('GLOBAL',E.rows,flush=True)
 if E.rows:
  sol=(E*B)[0,:]
  pol=[Poly(sum(v*x**k for v,(l,k) in zip(sol,cols) if l==j),x,domain=QQ) for j in range(1,N+1)]
  DD=lcm([t.clear_denoms()[0] for t in pol]); pol=[Poly(t.as_expr()*DD,x,domain=ZZ) for t in pol]
  common=igcd(*[int(c) for t in pol for c in t.all_coeffs()]); pol=[t.exquo_ground(common) for t in pol]
  if pol[-1].LC()<0:pol=[-t for t in pol]
  import hashlib
  print('degrees',[t.degree() for t in pol]);print('sha',hashlib.sha256(repr([[int(t.nth(k)) for k in range(d+1)] for t in pol]).encode()).hexdigest())
  print('contact rank',DomainMatrix.from_Matrix(H).convert_to(QQ).rank())
  return [[int(t.nth(k)) for k in range(d+1)] for t in pol]

cc=box(10,12,1)


