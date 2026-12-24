import sympy as s
from sympy.polys.rings import ring
from sympy.polys.fields import field
h,k=s.symbols('h k');K=s.QQ.frac_field(h,k)
R,x=ring('x',K); hh,kk=K.gens
g=[kk-b-c+(hh+b*c)*x-kk*hh*x*x for b,c in ((2,3),(1,3),(1,2))]
f=g[0]*g[1]*g[2]
def invlin(F,G):
 a,b,c=(G.get((i,),K.zero) for i in (2,1,0)); L,M=(F.get((i,),K.zero) for i in (1,0))
 out=(a*M-b*L-a*L*x)/(a*M*M-b*L*M+c*L*L)
 return R(out)
def rmd(u,g):return u.rem(g)
f1=[];bases=[]
for i,gi in enumerate(g):
 a,b,c=(gi.get((j,),K.zero) for j in (2,1,0))
 pr=R.one
 for j in range(3):
  if j!=i:pr=rmd(pr*invlin(g[j]-gi,gi),gi)
 G=f.exquo(gi);bases.append(G)
 f1.append((pr,rmd(-2*pr*pr*(2*a*x+b)/(b*b-4*a*c),gi)))
def reduce(N):
 U=sum((rmd(N*a,gi)*G for (_,a),gi,G in zip(f1,g,bases)),R.zero)
 A=(N-U.diff(x)*f+U*f.diff(x)/2).exquo(f)
 assert A.degree()<=4
 return [A.get((j,),K.zero) for j in range(5)]
def dt(F,t):return R.from_dict({m:c.diff(t) for m,c in F.items()})
r=[reduce(-x**i*dt(f,kk)/2) for i in range(5)]
e=[0,0,0,0,1]
def lead(v):
 if not v:return [K.zero,K.zero]
 n=min(m[1] for m in v.numer.monoms());d=min(m[1] for m in v.denom.monoms())
 def z(F,j):return sum(c*hh**m[0] for m,c in F.items() if m[1]==j)
 a=z(v.numer,n);b=z(v.denom,d);assert n-d>=-1
 if n-d==-1:return [a/b,z(v.numer,n+1)/b-a*z(v.denom,d+1)/b**2]
 if n==d:return [K.zero,a/b]
 return [K.zero,K.zero]
L=[s.zeros(5),s.zeros(5)]
for i in range(5):
 for j in range(5):
  v=r[i][j]*kk**(e[i]-e[j])+((e[i]-K(1)/2)/kk+1 if i==j else 0)
  c=lead(v)
  for l in range(2):L[l][i,j]=c[l].as_expr()
M,S0=L
ell=(M+2*s.eye(5)).T.nullspace(); X=(M+3*s.eye(5)).nullspace()
print('dims',len(ell),len(X),flush=True)
print('compat',[(d.T*S0*u).applyfunc(s.cancel) for d in ell for u in X],flush=True)

