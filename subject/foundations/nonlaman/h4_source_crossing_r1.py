
import sympy as s
from sympy.polys.rings import ring
r=s.symbols('r'); q=s.QQ; K=q.frac_field(r); R,y,E=ring('y,E',K)
rr=K.gens[0];sc=lambda a:K.from_sympy(s.Rational(a)); P=1+sc('3/2')*rr;k0=sc('3/2')*(1-rr)
def get(i,j,typ):
 def tr(x):return R.from_dict({(a,b):c for (a,b),c in x.items() if a<=i and b<=j})
 def mul(a,b):return tr(a*b)
 def binom(base,ex):
  out=R.zero; w=R.one
  for l in range(i+j+1):
   out+=sc(s.binomial(s.Rational(ex),l))*w;w=mul(w,base)
  return out
 T=mul((6+y+E*y)*(1-rr)/4,binom((y-E)/4,-1))-k0
 F=mul(binom(-y*rr,'1/2'),binom((-E+E*y*rr/2)/P,'1/2'))
 F=mul(F,binom((y-E)/4,'-5/2' if typ=='C' else '-3/2'))
 F=mul(F,-(3+E*y) if typ=='C' else R(-sc('1/2')))
 out=[K.zero]*6
 for l in range(i+j+1):
  t=F.get((i,j),K.zero)/sc(s.factorial(l))
  if typ=='C':out[l]+=t
  else:out[l]+=(1+2*l)*t;out[l+1]+=2*k0*t
  F=mul(F,T)
 return out

from fractions import Fraction as F
from math import comb, factorial
def mul(a,b):
 c=[F(0)]*(len(a)+len(b)-1)
 for i,u in enumerate(a):
  for j,v in enumerate(b): c[i+j]+=u*v
 return c
def scale(a,b): return [v*b for v in a]
def add(a,b):
 return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))]
def fall(m,j):
 n=1
 for i in range(j): n*=m-i
 return n

terms=[(0,1,'C',-5),(1,2,'C',-s.Rational(160,3)),(2,3,'C',-128),(0,0,'H',s.Rational(2,3)),(1,1,'H',s.Rational(8,3))]
V=[K.zero]*6
for i,j,typ,coeff in terms:
 fac=sc(coeff)*((1-rr)**2/4 if typ=='C' else K.one)
 V=[a+fac*b for a,b in zip(V,get(i,j,typ))]
x=s.symbols('x')
N=64;M=48;q0=F(3,7)
Btail=2*(N+2)**2*q0**(N+1)
assert q0*F(N+3,N+2)**2<F(1,2)
assert (1+q0)/(1-q0)**3<8
Gtail=F(3)**(M+1)/factorial(M+1)/(1-F(3,M+2))
lo_beta=F(1781791855968,10**12); hi_beta=F(1781791855969,10**12)
lo=hi=radius=F(0)
for j,v in enumerate(V):
 for d in range(4):
  pol=s.cancel(v.as_expr().subs(r,1-x)*(5-3*x)**d)
  if s.denom(pol).has(x):continue
  break
 else: raise AssertionError('denominator')
 p=[F(int(c.p),int(c.q))*F(2,7)**d for c in reversed(s.Poly(pol,x).all_coeffs())]
 B=[];power=[F(1)];bc=F(1); w=[F(3,7),F(-6,7)]
 for n in range(N+1):
  B=add(B,scale(power,bc)); power=mul(power,w);bc=(bc*(F(1,2)-d-n))/(n+1)
 C=mul(p,B)
 for n in range(M+1):
  mean=sum(v*F(comb(2*(k+n),k+n),4**(k+n)) for k,v in enumerate(C))
  c=mean*F(3,2)**n/(factorial(n)*(n+j+1))
  lo+=min(c*lo_beta**(j+n),c*hi_beta**(j+n))
  hi+=max(c*lo_beta**(j+n),c*hi_beta**(j+n))
 # Sum of positive G terms <= exp(3)<27, and beta^j<=32.
 radius+=sum(abs(z) for z in p)*2**j*(27*Btail+8*Gtail)
lo-=radius;hi+=radius
print('normalized R1 on entire certified R0 zero bracket:',float(lo),float(hi))
assert F(-206459642,10**8)<lo<=hi<F(-206459641,10**8)
