import sympy as s
from itertools import combinations
x,w=s.symbols('x w'); K=s.QQ.frac_field(w); PP=lambda f:s.Poly(f,x,domain=K)
d=(1,2,3);u=[(w-di)/(w+di) for di in d]
f=PP(x*(x-1)*s.prod(x+z for z in u)); fd=PP(s.diff(f.as_expr(),w)); inv=f.diff().invert(f)
G=s.zeros(4,4)
for j in range(4):
 R=-PP(x**j)*fd/2;U=(-2*R*inv).rem(f)
 V=(R-U.diff()*f+U*f.diff()/2).exquo(f)
 for i in range(4):G[j,i]=V.nth(i)
def red(R0):
 W=s.zeros(2,4)
 for j in range(2):
  R=s.cancel(x**j*R0)
  for m in (2,1):
   exact=s.cancel(f.diff().as_expr()/(2*x**m)-m*f.as_expr()/x**(m+1))
   fac=s.Poly(s.cancel(x**2*R),x).nth(2-m)/s.Poly(s.cancel(x**2*exact),x).nth(2-m)
   R=s.cancel(R-fac*exact)
  for i in range(4):W[j,i]=PP(R).nth(i)
 return W
R0=(x+u[0])*(x+u[1])*(x-1)**2/x**2; W=red(R0)
Wt=red((x+u[0])*(x+u[1])/x)
pairs=list(combinations(range(4),2));M=s.zeros(6,6)
for idx,(i,j) in enumerate(pairs):
 for k in range(4):
  if k!=j:
   pair=tuple(sorted([k,j]));M[idx,pairs.index(pair)]+=(1 if k<j else -1)*G[i,k]
  if i!=k:
   pair=tuple(sorted([i,k]));M[idx,pairs.index(pair)]+=(1 if i<k else -1)*G[j,k]
g=[(w+d[i])*s.prod(1-u[i]/u[j] for j in range(3) if j!=i) for i in range(3)]
U=s.prod(u);V=s.prod(1+v for v in u); C1=V/(2*w*U); scale=1/(V*g[0]*g[1])
row=lambda W,C:[K.from_sympy(s.cancel(C*(W[0,i]*W[1,j]-W[1,i]*W[0,j]))) for i,j in pairs]
M=M.applyfunc(s.cancel)
todom=K.from_sympy
S=[[todom(M[i,j]/(2*w)) for j in range(6)]for i in range(6)]
def deriv(r):
 return [r[j].diff(wg)/(2*wg)+sum(r[k]*S[k][j] for k in range(6)) for j in range(6)]
wg=K.gens[0]
A0=row(W,scale); A1=deriv(A0); A2=deriv(A1)
B0=row(Wt,scale*C1**2*U/2)
H0=[a+4*wg**2*b+s.Rational(4,3)*wg**4*c-s.Rational(2,3)*wg**2*d for a,b,c,d in zip(A0,A1,A2,B0)]
A=[H0]
for i in range(6):
 A.append(deriv(A[-1]));print('deriv',i+1,flush=True)
h=s.symbols('h');KH=s.QQ.frac_field(h); hh=KH.gens[0]
def neg(v):
 def p(p):return p.ring.from_dict({k:(-1)**k[0]*a for k,a in p.to_dict().items()})
 return K.field.new(p(v.numer),p(v.denom))
def toh(v):
 assert all(k[0]%2==0 for k in list(v.numer.to_dict())+list(v.denom.to_dict()))
 p=lambda u: KH.field.ring.from_dict({(k[0]//2,):a for k,a in u.to_dict().items()})
 return KH.field.new(p(v.numer),p(v.denom))
AA=[[toh((v+neg(v))/2) for v in row]+[toh((v-neg(v))/(2*wg)) for v in row] for row in A]
r0=s.Matrix([[v.as_expr().subs(h,16) for v in row] for row in AA]); piv=r0[:6,:].rref()[1]
print('pivots',piv,flush=True)
rows=[[AA[i][j] for i in range(6)]+[AA[6][j]] for j in piv]
for i in range(6):
 k=next(k for k in range(i,6) if rows[k][i]);rows[i],rows[k]=rows[k],rows[i]
 z=rows[i][i];rows[i]=[v/z for v in rows[i]]
 for k in range(6):
  if k!=i:
   z=rows[k][i]; rows[k]=[v-z*u for v,u in zip(rows[k],rows[i])]
coef=[-row[-1] for row in rows]+[KH.one]
assert all(sum(coef[i]*AA[i][j] for i in range(7))==0 for j in range(12))
print('verify all twelve columns: PASS',flush=True)
expr=[v.as_expr() for v in coef]; den=s.lcm([s.denom(v) for v in expr]); N=[s.factor(s.cancel(v*den)) for v in expr]
assert [s.degree(v,h) for v in N]==list(range(29,36))
assert s.Poly(N[0],h).LC()==1268460
print('degrees', [s.degree(v,h) for v in N],flush=True); print('leading',N[-1],flush=True)
def val(P,a):
 P=s.Poly(P,h);return min(i[0] for i,c in s.Poly(P.as_expr().subs(h,h+a),h).terms())
print('thresholds',{a:[val(v,a) for v in N] for a in (0,1,4,9)},flush=True)
t=s.symbols('t');v=s.symbols('v'); fall=lambda z,j:s.prod(z-i for i in range(j));
for a in (1,4,9):
 ll=min(val(F,a)-j for j,F in enumerate(N)); II=s.factor(sum(s.Poly(F.subs(h,t+a),t).nth(j+ll)*fall(v,j) for j,F in enumerate(N) if j+ll>=0));print('indicial',a,ll,II,'I(-1)=',II.subs(v,-1),flush=True)