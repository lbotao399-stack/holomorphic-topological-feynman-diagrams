import sympy as s
from math import comb,factorial
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

Z=s.Rational
def iv(x):return x if isinstance(x,tuple) else (F(x),F(x))
def add(a,b):
 a,b=iv(a),iv(b);return (a[0]+b[0],a[1]+b[1])
def mul(a,b):
 a,b=iv(a),iv(b);t=[x*y for x in a for y in b];return min(t),max(t)
def inv(a):
 a=iv(a);assert a[0]*a[1]>0;return 1/a[1],1/a[0]
def pwp(a,n):
 if n<0:return pwp(inv(a),-n)
 a=iv(a);assert a[0]>=0;return a[0]**n,a[1]**n
def total(v):
 out=iv(0)
 for w in v:out=add(out,w)
 return out
def bc(poly,sy,box):
 pp=s.Poly(poly,*sy)
 for v,(a,b) in zip(sy,box):
  pp=s.Poly(pp.as_expr().subs(v,Z(a)+(Z(b)-Z(a))*v),*sy)
 deg=pp.degree_list();a={i:F(c) for i,c in pp.terms()}
 out=[]
 for I in product(*(range(d+1) for d in deg)):
  out.append(sum(c*F.prod(comb(j,k) for j,k in zip(I,e))/F.prod(comb(d,k) for d,k in zip(deg,e)) for e,c in a.items() if all(x<=y for x,y in zip(e,I))))
 return min(out),max(out)
# F has no .prod; integer product helper.
from math import prod
def bc(poly,sy,box):
 pp=s.Poly(poly,*sy)
 for v,(a,b) in zip(sy,box):
  pp=s.Poly(pp.as_expr().subs(v,Z(a)+(Z(b)-Z(a))*v),*sy)
 deg=pp.degree_list();co={i:F(c) for i,c in pp.terms()}
 out=[]
 for I in product(*(range(d+1) for d in deg)):
  out.append(sum(c*F(prod(comb(j,k) for j,k in zip(I,e)),prod(comb(d,k) for d,k in zip(deg,e))) for e,c in co.items() if all(x<=y for x,y in zip(e,I))))
 return min(out),max(out)

def log_bounds(n):
 n=F(n);m=0
 while n>=2:n/=2;m+=1
 while n<1:n*=2;m-=1
 def series(v):
  u=(v-1)/(v+1)
  p=sum(2*u**(2*j+1)/F(2*j+1) for j in range(40))
  return p,p+2*u**81/(81*(1-u*u))
 a,b=series(n);c,d=series(F(2))
 return (a+m*c,b+m*d) if m>=0 else (a+m*d,b+m*c)
def gamma_lower(eps):
 return 2/(log_bounds(16/eps)[1]+eps)-eps/(1-eps)
def gamma_upper(eps):
 q=1-eps;L=log_bounds(16/eps)[0];M=log_bounds(1/eps)[1]
 K=L-eps*(3+M);E=2+eps*(2/q+M/2)
 return (E/K-eps)/q

# extra endpoint pin restriction from exact F and elementary elliptic upper bound
aa,du,gg,z,k=s.symbols('aa du gg z k')
FF=6*du**2*aa**3-28*du**2*aa**2+38*du**2*aa-12*du**2-5*du*aa**2+13*du*aa-4*du+gg*(-6*du**2*aa**3+28*du**2*aa**2-34*du**2*aa+12*du**2+5*du*aa**2-19*du*aa+14*du+aa-2)-aa+1
ggmax=F(27,100)
assert gamma_upper(F(76,10000))<ggmax
assert bc(FF,(aa,du,gg),((F(0),F(1,100)),(F(23,100),F(26,100)),(F(0),ggmax)))[1]<0


A=112*k**2*z**3 - 32*k**2*z**2 + 8*k**2*z - 40*k**2 - 60*k*z**3 - 10*k*z**2 -12*k*z +34*k+15*z**2+6*z-9
B=-(z+1)*(224*k**3*z**3-64*k**3*z**2-80*k**3*z+16*k**3-120*k**2*z**3-48*k**2*z**2+204*k**2*z-84*k**2+45*k*z**2-140*k*z+71*k+30*z-18)
q=(1+z)*k

q=(1+z)*k
frow=s.Poly(s.expand(s.cancel((A+B*(1-gg)).subs({z:1-aa,k:(1-aa*du)/2})/aa**2)),aa,du,gg)


def beta_gamma(q):
 d=n=F(0)
 for j in range(145):
  a=F(comb(2*j,j),4**j)**2*q**j
  d+=a;n+=a/(2*(j+1))
 qT=q**145/(1-q)
 return (n/(d+qT),(n+qT/(2*146))/d)
def bounds(al,ah,dl,dh,gl,gh):
 return bc(frow.as_expr(),(aa,du,gg),((al,ah),(dl,dh),(gl,gh)))

R0,R1=[s.Poly(frow.as_expr(),gg).nth(k) for k in range(2)]
A0,A1=[s.Poly(FF,gg).nth(k) for k in range(2)]
CP=s.factor(R0*A1-R1*A0)
print('CP endpoint',s.factor(CP.subs(aa,0)),flush=True)
print('CP alpha expansion at D=1/6',s.factor(CP.subs(du,s.Rational(1,6))),flush=True)
print('R1 min',bc(R1,(aa,du),((F(0),F('.01')),(F(1,6),F('.23')))),flush=True)

Q=s.Poly(s.cancel((CP-CP.subs(aa,0))/aa),aa,du).as_expr()
en=( (F(0),F('.01')), (F(1,6),F('.23')) )
for name,P in [('R1',R1),('A1',A1)]:
 l=bc(P,(aa,du),en)[0];print(name,'endpoint',l,float(l));assert l>0
assert bc(CP,(aa,du),en)[0]>=0
assert s.expand(CP.subs(aa,0)-(2*du+1)**2*(6*du-1)**2)==0
for id,al,ah,dl,dh in [
 ('9915','.0144','.0186','.222','.235'),('9935','.0089','.0146','.212','.228'),
 ('0988','.0184','.0251','.229','.244'),('0982','.0249','.0355','.239','.260'),
 ('0973','.0351','.0491','.255','.282'),('0960','.0484','.0665','.277','.314')]:
 co=(tuple(map(F,(al,ah))),tuple(map(F,(dl,dh))))
 m=[bc(P,(aa,du),co)[0] for P in (CP,R1,A1)]
 print(id,*map(float,m));assert min(m)>0

