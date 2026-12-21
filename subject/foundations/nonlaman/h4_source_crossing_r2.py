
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
 out=[K.zero]*(i+j+2)
 for l in range(i+j+1):
  t=F.get((i,j),K.zero)/sc(s.factorial(l))
  if typ=='C':out[l]+=t
  else:out[l]+=(1+2*l)*t;out[l+1]+=2*k0*t
  F=mul(F,T)
 return out

def rjets(n):
 terms=[]
 for a,coef in [(n,-sc(s.Rational(4*n*n+8*n+3,3))), (n+1,-sc(s.Rational(16*(n+1)*(2*n+3),3))), (n+2,-sc(s.Rational(64*(n+1)*(n+2),3)))]:
  if a>0: terms.append((a-1,a,'C',coef))
 terms.append((n,n,'H',sc('8/3')))
 if n>0:terms.append((n-1,n-1,'H',sc('2/3')))
 V=[K.zero]*(2*n+5)
 for i,j,typ,c in terms:
  fac=c*((1-rr)**2/4 if typ=='C' else K.one)
  for l,v in enumerate(get(i,j,typ)): V[l]+=fac*v
 assert not V[-1]
 assert V[-2].as_expr().subs(r,0)==s.Rational(16*(-1)**(n+1)*3**(n+2),8**(2*n+3)*s.factorial(n)*s.factorial(n+1))
 return V[:-1]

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

V=rjets(2);x=s.symbols('x')
P=[[F(int(c.p),int(c.q)) for c in reversed(s.Poly(s.cancel(v.as_expr().subs(r,1-x)*(5-3*x)**4*(s.Rational(2,3)/x)**j),x).all_coeffs())] for j,v in enumerate(V)]
def delta(m,d):
 ans=[]
 for j in range(d,8):ans=add(ans,scale(P[j],fall(j,d)*fall(m,j-d)))
 return ans
def bern(a):return [sum(a[i]*F(comb(k,i),comb(9,i)) for i in range(min(k+1,len(a)))) for k in range(10)]
d=[max(bern(delta(22,k))) for k in range(8)];assert d[0]<0 and max(d)<=0
print('Bernstein maxima for differences at m=22:',d)
N=125;M=110;q0=F(3,7)
z=s.symbols('z');assert all(c>=0 for c in s.Poly((z+2)**3-(z+s.Rational(7,2))*(z+1)**2,z).all_coeffs())
assert q0*F(N+3,N+2)**3<F(1,2)
E=2*(N+2)**3*q0**(N+1)
B=[];power=[F(1)];bc=F(1);w=[F(3,7),F(-6,7)]
for n in range(N+1): B=add(B,scale(power,bc));power=mul(power,w);bc=(bc*(F(-7,2)-n))/(n+1)
a=[F(comb(2*n,n),4**n) for n in range(M+10+N)]
L=[sum(v*a[i+k] for i,v in enumerate(B)) for k in range(M+10)]
mom=[]
for m in range(M+1):
 p=delta(m,0);mean=sum(c*L[m+k] for k,c in enumerate(p));err=sum(abs(c) for c in p)*E
 mom.append((mean,err))
assert all(v+e<0 for v,e in mom[:6]);assert all(v-e>0 for v,e in mom[6:22])
print('Certified Taylor coefficient signs: m=0–5 negative, 6–21 positive, ≥22 negative.')
bound=sum(sum(abs(v) for v in p) for p in P);assert F(7,4)**7<64
def certify(beta):
 assert 0<=beta<=12
 u=F(3,2)*beta; means=sum(v*u**m/(factorial(m)*(m+1)) for m,(v,e) in enumerate(mom))
 err=sum(e*u**m/(factorial(m)*(m+1)) for m,(v,e) in enumerate(mom))
 assert F(18,M+2)*F(M+3,M+2)**7<F(1,2)
 err+=16*bound*(M+2)**7*F(18)**(M+1)/factorial(M+1)
 lo,hi=[F(16,2401)*v for v in (means-err,means+err)]
 print('beta bracket endpoint:',beta,float(lo),float(hi))
 return lo,hi
assert certify(2)[1]<0 and certify(3)[0]>0 and certify(11)[0]>0 and certify(12)[1]<0
brackets=[(F(2961685475601,1099511627776),F(1480842737801,549755813888)),(F(6306455957501,549755813888),F(12612911915003,1099511627776))]
assert certify(brackets[0][0])[1]<0 and certify(brackets[0][1])[0]>0
assert certify(brackets[1][0])[0]>0 and certify(brackets[1][1])[1]<0
assert all(hi-lo==F(1,2**40) for lo,hi in brackets)
print('Exactly two positive simple roots, isolated in dyadic brackets:',brackets)
