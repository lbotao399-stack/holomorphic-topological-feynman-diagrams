import pickle,sys
from fractions import Fraction as F
from math import comb
from functools import lru_cache
from sympy.polys.domains import QQ_I as G
from sympy.polys.rings import ring
from collections import Counter
src='def ipow(j):\n if j==1:return (),F(1)\n if j<=0:return tuple((F(comb(-j,h),2*h+1),-h,0) for h in range(-j+1)),F(0)\n a,b=ipow(j-1);r=j-1\n return ((F(1,2*r),r,-r),*((F(2*j-3,2*j-2)*x,i,m) for x,i,m in a)),F(2*j-3,2*j-2)*b\n@lru_cache(None)\ndef ch(k,l,A,B):\n T=A+B+A*B;BB=1+B;CC=1+A\n al=F(3,2)+k;be=1/al\n for h in range(1,6-k):be*=h/(al+h)\n M,N=k+1,l+1\n a=b=F()\n for h in range(7-N):\n  z0=2*be*comb(6-N,h)*(-1)**h\n  for j in range(N+h+1):\n   u,v=ipow(7-M-j);c=z0*comb(N+h,j)*(-1)**(N+h-j);q=k+l+h\n   for x,i,m in u:a+=c*x*T**(q+i)*BB**(l-k+5+m)*CC**(5+m)\n   if v:b+=c*v*T**q*BB**(l-k+5)*CC**5\n return a,b\n\nK={}'
exec('@lru_cache(None)\n'+src[src.index('def ipow'):src.index('\nK={}',src.index('def ipow'))].replace('F()','G.zero').replace('F(0)','G.zero').replace('F(3,2)','G(3,0)/2').replace('F(comb(-j,h),2*h+1)','G(comb(-j,h),0)/(2*h+1)').replace('F(1,2*r)','G(1,0)/(2*r)').replace('F(2*j-3,2*j-2)','G(2*j-3,0)/(2*j-2)').replace('F(1)','G.one'))
Rows=pickle.load(open(sys.argv[1],'rb'))
R,x,y,z=ring('x,y,z',G)
a=G(0,1);b=G(-3,-3)/4;y0=G.one/3
X=x;Y=y+y0;Z=z
U=a*b*X*Y+a*X*Z+b*Y*Z
V=a*b*(1-X)*(1-Y)+a*(1-X)*(1-Z)+b*(1-Y)*(1-Z)
terms=[a*X,b*Y,Z,a*(1-X),b*(1-Y),1-Z,U,V]
deg=6
tr=lambda v: R.from_dict({e:c for e,c in v.items() if sum(e)<=deg})
def tm(u,v):
 if len(u)>len(v):u,v=v,u
 d={}
 for (i,j,k),a in u.items():
  N=deg-i-j-k
  for (p,q,r),b in v.items():
   if p+q+r<=N:
    e=(i+p,j+q,k+r);d[e]=d.get(e,G.zero)+a*b
 return R.from_dict({e:c for e,c in d.items() if c})
powers=[[R.one] for _ in terms]
for m,t in zip(powers,terms):
 for h in range(16):m.append(tr(m[-1]*t))
P=R.zero;Q=R.zero;counts=Counter()
for (i,j,k,l,m,n,p,q,r,s),c in Rows.items():
 if i+k+p+q>deg:continue
 counts[i+k+p+q]+=1
 A,B=ch(r,s,a,b)
 h=R.one
 for pp,e in zip(powers,(i,j,k,l,m,n,p,q)):h=tm(h,pp[e])
 P+=h*(A*c);Q+=h*(B*c)
assert counts == Counter({6:48})
assert all(sum(e)==6 and e[1]==0 for v in (P,Q) for e in v)
import sympy as S
t,h=S.symbols('t h');I=S.I
def val(v):
 f=sum(S.sympify(str(c).replace('I','I'))*((1+t)/2)**i*((1-t)/2)**k for (i,j,k),c in v.items() if sum((i,j,k))==6)
 # t here is positive (x>z), U=(epsilon/2)X(t-i).
 F=S.Poly(f,t)
 H=S.sqrt(1/(1-I))
 # substitution h=sqrt(t/(t-i)); t=-i*h^2/(1-h^2).
 # kernel becomes 2*(-i)^(-9) * h^(2j-8)*(1-h^2)^(8-j)*(-i)^j
 res=0
 for (j,),c in F.terms():
  for k in range(9-j):
   p=2*j-8+2*k
   res+=c*2*(-I)**(j-9)*(-1)**k*S.binomial(8-j,k)*H**(p+1)/(p+1)
 return S.simplify(res)
M,N=val(P),val(Q)
base=S.sqrt(2)*(1-3*I)/S.sqrt(1+I)
assert S.simplify(M/base-(835240+3147817*I)/619934515200)==0
assert S.simplify(N/base-(362-3491*I)/536739840)==0
print("PASS: both exact signed half-edge moments; transcendence implies nonzero combination")
