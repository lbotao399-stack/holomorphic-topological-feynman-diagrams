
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
for i,j,typ,c in terms:
 fac=sc(c)*((1-rr)**2/4 if typ=='C' else K.one)
 V=[a+fac*b for a,b in zip(V,get(i,j,typ))]
x=s.symbols('x')
P=[[F(int(c.p),int(c.q)) for c in reversed(s.Poly(s.cancel(v.as_expr().subs(r,1-x)*(5-3*x)**3*(s.Rational(2,3)/x)**j),x).all_coeffs())] for j,v in enumerate(V)]
def delta(m,d):
 ans=[]
 for j in range(d,6):ans=add(ans,scale(P[j],fall(j,d)*fall(m,j-d)))
 return ans
def bern(a):return [sum(a[i]*F(comb(k,i),comb(7,i)) for i in range(min(k+1,len(a)))) for k in range(8)]
f=[min(bern(delta(13,d))) for d in range(6)];assert f[0]>0 and min(f)>=0
print('Bernstein minima for forward differences at m=13:',f)
N=100; M=80;q0=F(3,7)
assert q0*F(N+3,N+2)**2<F(1,2)
E=2*(N+2)**2*q0**(N+1)
B=[];power=[F(1)];bc=F(1);w=[F(3,7),F(-6,7)]
for n in range(N+1): B=add(B,scale(power,bc));power=mul(power,w);bc=(bc*(F(-5,2)-n))/(n+1)
a=[F(comb(2*n,n),4**n) for n in range(M+8+N)]
L=[sum(v*a[i+k] for i,v in enumerate(B)) for k in range(M+8)]
mom=[]
for m in range(M+1):
 p=delta(m,0);mean=sum(c*L[m+k] for k,c in enumerate(p));err=sum(abs(c) for c in p)*E
 mom.append((mean,err))
assert all(v+e<0 for v,e in mom[:13]);print('All m=0 through 12 strictly negative.')
bound=sum(sum(abs(v) for v in p) for p in P);assert F(7,4)**5<25
def certify(beta):
 assert 0<=beta<=7
 u=F(3,2)*beta; means=sum(v*u**m/(factorial(m)*(m+1)) for m,(v,e) in enumerate(mom))
 err=sum(e*u**m/(factorial(m)*(m+1)) for m,(v,e) in enumerate(mom))
 assert F(21,2*(M+2))*F(M+3,M+2)**5<F(1,2)
 err+=10*bound*(M+2)**5*F(21,2)**(M+1)/factorial(M+1)
 lo,hi=[F(8,343)*v for v in (means-err,means+err)]
 print('beta bracket endpoint:',beta,float(lo),float(hi))
 return lo,hi
left,right=F(6860192636447,10**12),F(6860192636448,10**12)
_,hi=certify(left);lo,_=certify(right)
assert hi<0 and lo>0
print('Unique positive root of R1:',left,right)
