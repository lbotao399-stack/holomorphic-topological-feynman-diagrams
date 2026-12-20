import sympy as s
from itertools import combinations
from functools import lru_cache
x,y,h=s.symbols('x y h'); K=s.QQ.frac_field(h); hh=K.gens[0]
PP=lambda q:s.Poly(q,x,domain=K)
d=(1,2,3); A=PP((x-d[0])*(x-d[1])); P=PP(s.prod(x-ai for ai in d)); D=PP(x*x-h); f=P*D
ld=s.invert(P*D.diff(),D)
@lru_cache(None)
def reduce(N,m):
 for j in range(m,0,-1):
  V=((N*ld).rem(D)).mul_ground(1/(s.Rational(1,2)-j))
  N=(N-((V.diff()*D+(V*D.diff()).mul_ground(s.Rational(1,2)-j))*P+(V*D*P.diff()).mul_ground(s.Rational(1,2)))).exquo(D)
 while N.degree()>3:
  B=PP(x**(N.degree()-4)); r=B.diff()*f+(B*f.diff()).mul_ground(s.Rational(1,2))
  N-=r.mul_ground(N.LC()/r.LC())
 return [K.from_sympy(N.nth(j)) for j in range(4)]
G=[reduce(PP(x**j/2),1) for j in range(4)]
pairs=list(combinations(range(4),2)); S=[[K.zero]*6 for i in range(6)]
for a,(i,j) in enumerate(pairs):
 for c in range(4):
  for l,r,v in [(c,j,G[i][c]),(i,c,G[j][c])]:
   if l!=r:S[a][pairs.index(tuple(sorted((l,r))))]+=v if l<r else -v
e1=sum(d);e2=sum(i*j for i,j in combinations(d,2));e3=s.prod(d)
T=(h+e2)*(x*y+h)-(h*e1+e3)*(x+y)
U=(h*e1+e3)*(x*y+h)-(h*h+h*e2)*(x+y)
dd=s.prod(h-ai**2 for ai in d)
Scl=-(h-d[0]**2)*(h-d[1]**2)*(h-d[2]**2)**2/(
 s.prod(d[0]-ai for ai in d[1:])*s.prod(d[1]-d[i] for i in [0,2]))
rows=[K.zero]*6
rv=lambda i,m:reduce(PP(x**i)*A,m)
for m,F in [(3,5*h*U*T*T/dd**2),(2,-U/dd-2*h*U*T/dd**2),(1,-h*U/(3*dd**2))]:
 for (a,b),coef in s.Poly(F,x,y).terms():
  va=rv(a,m);vb=rv(b+1,m)
  vc=rv(a+1,m);vd=rv(b,m)
  fac=K.from_sympy(s.cancel(Scl*coef))
  for i,(c,e) in enumerate(pairs):
   rows[i]+=fac*(va[c]*vb[e]-vc[c]*vd[e])
 print('assembled denominator order',m,flush=True)
print('row at h=16', [v.as_expr().subs(h,16) for v in rows],flush=True)
V=[rows]
def dg(v):
 return [v[i].diff(hh)+sum(v[j]*S[j][i] for j in range(6)) for i in range(6)]
for i in range(6):
 V.append(dg(V[-1]));print('cyclic',i+1,flush=True)
test=s.Matrix([[v.as_expr().subs(h,16) for v in row] for row in V[:6]])
print('cyclic rank',test.rank(),flush=True)
assert test.rank()==6
W=[[V[i][j] for i in range(7)] for j in range(6)]
for i in range(6):
 q=next(q for q in range(i,6) if W[q][i]);W[i],W[q]=W[q],W[i]
 z=W[i][i];W[i]=[v/z for v in W[i]]
 for j in range(6):
  if j!=i:
   z=W[j][i];W[j]=[a-z*b for a,b in zip(W[j],W[i])]
coef=[-W[i][-1] for i in range(6)]+[K.one]
assert all(sum(coef[i]*V[i][j] for i in range(7))==0 for j in range(6))
Den=s.lcm([s.denom(v.as_expr()) for v in coef])
N=[s.factor(v.as_expr()*Den) for v in coef]
print('degrees', [s.degree(n,h) for n in N],flush=True)
print('leading operator coefficient',N[-1],flush=True)
print('at h=16',[v.subs(h,16) for v in N],flush=True)
