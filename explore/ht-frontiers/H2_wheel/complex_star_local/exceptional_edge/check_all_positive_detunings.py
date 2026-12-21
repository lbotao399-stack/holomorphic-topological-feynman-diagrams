import sympy as S,pickle,sys
from fractions import Fraction as F
from functools import lru_cache
from math import comb
src='def ipow(j):\n if j==1:return (),F(1)\n if j<=0:return tuple((F(comb(-j,h),2*h+1),-h,0) for h in range(-j+1)),F(0)\n a,b=ipow(j-1);r=j-1\n return ((F(1,2*r),r,-r),*((F(2*j-3,2*j-2)*x,i,m) for x,i,m in a)),F(2*j-3,2*j-2)*b\n@lru_cache(None)\ndef ch(k,l,A,B):\n T=A+B+A*B;BB=1+B;CC=1+A\n al=F(3,2)+k;be=1/al\n for h in range(1,6-k):be*=h/(al+h)\n M,N=k+1,l+1\n a=b=F()\n for h in range(7-N):\n  z0=2*be*comb(6-N,h)*(-1)**h\n  for j in range(N+h+1):\n   u,v=ipow(7-M-j);c=z0*comb(N+h,j)*(-1)**(N+h-j);q=k+l+h\n   for x,i,m in u:a+=c*x*T**(q+i)*BB**(l-k+5+m)*CC**(5+m)\n   if v:b+=c*v*T**q*BB**(l-k+5)*CC**5\n return a,b\n\nK={}'
exec('@lru_cache(None)\n'+src[src.index('def ipow'):src.index('\nK={}',src.index('def ipow'))])
e=S.symbols('e',positive=True);i=S.I
a=i;b=-(1+e)*(1+i)/2;y0=e/(1+e)
rows=pickle.load(open(sys.argv[1],'rb'))
from collections import Counter,defaultdict
from sympy.polys.domains import QQ_I as G
z=G(0,1);c0=-(1+z)/2;c1=(1-z)/2
group=defaultdict(lambda:G.zero)
for (I,J,K,L,M,N,P,Q,r,s),c in rows.items():
 m=8-(K+P+Q)
 if I or m<0 or m>N:continue
 group[r,s,J+P,Q]+=c*(-1)**m*comb(N,m)*c0**(J+M+P)*z**L*c1**Q
g2=defaultdict(lambda:0)
for (r,s,n,q),c in group.items():
 if c: g2[r,s]+=G.to_sympy(c)*e**n
group=g2
assert len(rows)==15842 and len(group)==19
ans=[0,0]
for (r,s),h in group.items():
 for j,v in enumerate(ch(r,s,a,b)):ans[j]+=h*v

P=[1155-64575*i,235308-3160*i,21494+308886*i,-164612+33288*i,-20461-22523*i,-3552-1856*i]
Q=[-385+21525*i,489+2465*i]
ps,qs=[sum(c*e**(len(x)-k-1) for k,c in enumerate(x)) for x in (P,Q)]
assert S.cancel(ans[0]*90090-e**10*(e+i)*ps,extension=i)==0
assert S.cancel(ans[1]*30030-e**10*(e+i)**5*qs,extension=i)==0
a=S.Poly(S.im(S.expand(-ps*S.conjugate((e+i)**4*qs))),e)
assert a.degree()==9 and all(c<0 for c in a.all_coeffs())
assert a.nth(0)==-7848096 and a.nth(9)==-463473850
z=(e+i)**4*qs
h=S.Poly(S.expand(-25*S.re(ps*S.conjugate(z))-54*S.re(z*S.conjugate(z))),e)
t=S.symbols("t")
b=S.Poly(h.as_expr().subs(e,S.Rational(49,100)+t/50),t);n=b.degree()
bc=[sum(b.nth(j)*S.Rational(comb(k,j),comb(n,j)) for j in range(k+1)) for k in range(n+1)]
assert n==10 and all(v>0 for v in bc)
E=F(51,100);N=200
up=sum(E**2/(E**2+F(j,N)**4) for j in range(N))/N
assert up<F(18,25)
print("PASS: corrected angular branch, exact Gaussian source, nonzero Q and compact real-interval certificate")