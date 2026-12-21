import pickle,sys
from math import comb
Rows=pickle.load(open(sys.argv[1],'rb'))
assert len(Rows)==15842
from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
from math import factorial
from sympy.polys.domains import QQ_I as Z
from sympy.polys.rings import ring
import sympy as S
R,u,v=ring('u v',Z);H,t=ring('t',Z);I=Z(0,1);a=I;C=1+a;b=-a/C
rows=Rows
@lru_cache(None)
def gh(n):
 if n==0:return F(1)
 if n>0:return (F(n)-F(1,2))*gh(n-1)
 return gh(n+1)/(F(n)+F(1,2))
@lru_cache(None)
def d0(r,s):return C**(r-s)*gh(r+1)*gh(s+1)*gh(4-r-s)/gh(7)
tab=defaultdict(lambda:Z.zero)
for (i,j,k,l,m,n,p,q,r,s),c in rows.items():
 K=r+s
 deg=p+q+K
 if deg not in (8,9) or not c:continue
 z=c*a**(i+l)*b**(j+m)*d0(r,s)
 e,f=i+j+k+p,l+m+n+q
 key=p,q,e,f
 if deg==9:
  tab[key+("1",)]+=z
 else:
  tab[key+("base",)]+=z
  d=F(9,2)-K
  jp=-r+F(2*r+3,2)*F(2*s+3,2)/(1-d)
  tab[key+("1",)]+=z*(jp-(j+m)/a)
  for name,x in [('i',i),('j',j),('l',l),('m',m)]:tab[key+(name,)]+=z*x
@lru_cache(None)
def fun(p,q,m):
 x=u-v;y=(u-v+I*(u+v))/2
 z=(R.one,x,y)[m]*u**p*(1-u)**q
 H0=R.zero
 for (j,k),c in z.items():H0+=c*u**j*((2-u)**(k+1)-(-u)**(k+1))/(k+1)
 return sum(c*factorial(9-j)/(gh(5-j)*gh(5)) for (j,_),c in H0.items())
res=H.zero
Kv=H.zero
for p,q,e,f in sorted(set(k[:4] for k in tab)):
 g=lambda name:tab[p,q,e,f,name]
 assert not g("base")
 for z in [g("1"),g("i"),g("j"),g("l"),g("m")]:
  if z:break
 else:continue
 M=fun(p,q,0)

 if g("i"):Kv-=M*g("i")*t**(e-1)*(1-t)**f/2
 if g("l"):Kv+=M*g("l")*t**e*(1-t)**(f-1)/2
 if g("j"):Kv+=M*Z(F(-1,4),F(1,4))*g("j")*t**(e-1)*(1-t)**f
 if g("m"):Kv-=M*Z(F(-1,4),F(1,4))*g("m")*t**e*(1-t)**(f-1)
 res+=M*g("1")*t**e*(1-t)**f
 if g("i"):res+=fun(p,q,1)*g("i")*t**(e-1)*(1-t)**f
 if g("l"):res-=fun(p,q,1)*g("l")*t**e*(1-t)**(f-1)
 if g("j"):res+=(fun(p,q,2)-I*t*M)*g("j")*t**(e-1)*(1-t)**f
 if g("m"):res-=(fun(p,q,2)-I*t*M)*g("m")*t**e*(1-t)**(f-1)
print('exact longitudinal finite-shift master',S.factor(res.as_expr(),extension=S.I),flush=True)
assert res.evaluate(t,Z(F(1,2)))==Z(F(-109,22579200),F(-181,22579200))
G,rem=divmod(res,t**9*(1-t)**9)
assert not rem
# Full physical finite shift at theta=pi/2: normal Jacobian 2, phase -1, common factor pi.
out=-2*sum((c*gh(k+4)*gh(4)/factorial(k+8) for (k,),c in G.items()),Z.zero)
print('full finite shift divided by pi^2',out,flush=True)

print("v jet scalar",S.factor(Kv.as_expr(),extension=S.I))
G1,rem1=divmod(Kv*(t-F(1,2)),t**9*(1-t)**9)
assert not rem1
I1=sum((c*gh(k+4)*gh(4)/factorial(k+8) for (k,),c in G1.items()),Z.zero)
print("I1 divided by pi",I1)

assert not Kv and not I1
assert out==Z(F(109,40320),F(181,40320))
assert F(6904,567567)==F(13808,567567)/2
print('entire regular v-jet trace is zero; generic-angle finite coefficient exact')
