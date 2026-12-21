import sympy as s
from sympy.polys.rings import ring
from sympy.polys.domains import QQ_I
from functools import lru_cache
F=QQ_I;R,x,y,u=ring('x,y,u',F); I=F.imag_unit
M=6
def con(c):return [R(c)]+[R.zero]*M
def lift(L):return [R(v) for v in L]+[R.zero]*(M+1-len(L))
def add(a,b):return [x+y for x,y in zip(a,b)]
def mul(a,b):
 out=[R.zero]*(M+1)
 for i in range(M+1):
  if a[i]:
   for j in range(M+1-i):
    if b[j]:out[i+j]+=a[i]*b[j]
 return out
def scale(a,v):return [v*x for x in a]
def inv(a):
 a0=a[0].get((0,0,0),F.zero)
 assert a[0]==R(a0) and a0
 out=[R.one/a0]
 for i in range(1,M+1):out.append(-sum(a[j]*out[i-j] for j in range(1,i+1))/a0)
 return out
def prod(*L):
 out=con(1)
 for v in L:out=mul(out,v)
 return out
dot=lambda a,b:a[0]*b[0]+a[1]*b[1]
sub=lambda a,b:tuple(x-y for x,y in zip(a,b))
neg=lambda a:tuple(-x for x in a)
a=(x-u*y,y+u*x);b=(x+u*y,y-u*x);d=(-2*u*y,2*u*x)
Fs=[a[0]-b[0],a[0]+b[0],2*a[0],2*b[0]]
need=[2,4,6]
dep=7
common=s.prod(q**dep for q in Fs)
def pick(so):
 for j,q in enumerate(Fs):
  if q==so:return j,1
  if -q==so:return j,-1
 raise ValueError(so)
@lru_cache(None)
def quo(ia,ib,da,db):
 order=[dep]*4;order[ia]-=da;order[ib]-=db
 assert min(order)>=0
 return s.prod(Fs[j]**d for j,d in enumerate(order))
S={j:R.zero for j in need}
for cs,J in [((a,b,neg(b)),b),((b,a,neg(a)),a)]:
 for c in cs:
  ra=lift([-I*d[0],-dot(d,c)])
  rb=lift([-I*J[0],-dot(J,c)])
  qc=lift([-1,2*I*c[0],dot(c,c)])
  qp=lift([3,2*I*c[0],dot(c,c)])
  H=scale(prod(ra,rb,inv(qc),inv(qp)),4)
  e1,e2=[p for p in cs if p!=c]
  i0,s0=pick(c[0]-e1[0]);i1,s1=pick(c[0]-e2[0])
  h0=I*dot(sub(c,e1),sub(c,e1))/2;h1=I*dot(sub(c,e2),sub(c,e2))/2
  for j in need:
   for p in range(j+1):
    for q in range(j+1-p):
     P=H[j-p-q]*h0**p*h1**q*s0**(p+1)*s1**(q+1)
     S[j]+=R.from_dict({e:F.convert(w.x) for e,w in P.items() if w.x})*quo(i0,i1,p+1,q+1)
Pa=lift([9,0,6*dot(a,a)+4*a[0]**2,0,dot(a,a)**2])
Pb=lift([9,0,6*dot(b,b)+4*b[0]**2,0,dot(b,b)**2])
G=add(scale(lift([3,0,dot(a,a)]),-I*b[0]),scale(lift([3,0,dot(b,b)]),-I*a[0]))
simple=prod(lift([0,0,8*I*d[0]]),G,inv(Pa),inv(Pb))
xs,ys,us=s.symbols('x y u',real=True)
expr={}
for j in need:
 h=S[j]+simple[j]*common
 q,r=h.div(common)
 print('remaining terms',j,len(r),flush=True)
 F=(s.factor(q.as_expr(xs,ys,us)) if not r else s.factor(s.cancel(h.as_expr(xs,ys,us)/common.as_expr(xs,ys,us))))
 expr[j]=F;print('mode top',j,F,flush=True)
for c in [(s.Integer(0),1),(s.Rational(1,2),s.sqrt(3)/2)]:
 cs,ss=c
 if cs==0:
  q=expr[4];T=s.factor(q+q.subs({xs:ys,ys:-xs},simultaneous=True))
 else:
  q=expr[6];T=s.factor(q+q.subs({xs:cs*xs+ss*ys,ys:-ss*xs+cs*ys},simultaneous=True)+q.subs({xs:-cs*xs+ss*ys,ys:-ss*xs-cs*ys},simultaneous=True))
 if cs==0: expected=30976*us*xs*ys*(us**2-1)*(xs**2-ys**2)/243
 else: expected=34976*us*xs*ys*(us**2-3)*(3*us**2-1)*(xs**2-3*ys**2)*(3*xs**2-ys**2)/729
 assert s.factor(T-expected)==0
 print('signed first top shell coefficient',c,T,flush=True)
