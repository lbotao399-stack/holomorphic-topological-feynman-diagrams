import sympy as S
from fractions import Fraction as Q
from math import comb
b,t,z=S.symbols('b t z')
q=Q(162,215)
A=b*(b-1)*(b*t*t+10*b*t-7*b+5*t*t-2*t-7)
B=-b**3*t*t-2*b**3*t-b**3-12*b*b*t*t+10*b*b*t+6*b*b+15*b*t*t-18*b*t+7*b+10*t*t-14*t
D=z**3*(215*z+53)**2
U=(1-z)*(323575*z**3+552765*z*z-283155*z-92441)
V=164045*z**4+47824*z**3-697590*z*z+304664*z+46225
for p,w in [(A,U),(B,V)]:
 assert S.cancel(-p.subs({b:1/z,t:S.Rational(q)/(1+z-S.Rational(q))})*D-w)==0
a=Q(1);d=m=Q(0)
for j in range(150):
 d+=a;m+=a*Q(2*j+1,2*j+2);a*=q*Q(2*j+1,2*j+2)**2
e=a/(1-q);ml,mh=m/(d+e),(m+e)/d
def vec(f,l,h):
 p=S.Poly(f,z)
 return [sum(Q(a)*comb(k,j)*l**(k-j)*(h-l)**j*Q(comb(i,j),comb(4,j)) for (k,),a in p.terms() for j in range(min(i,k)+1)) for i in range(5)]
def signs(l,h):
 return ''.join('+' if min(a+b*ml,a+b*mh)>0 else '-' if max(a+b*ml,a+b*mh)<0 else '?' for a,b in zip(vec(U,l,h),vec(V,l,h)))
lim=2*q-1
assert signs(lim,Q(1))=='-+++-'
for pin,sg in [(lim,'-'),(Q('.528'),'-'),(Q('.529'),'+'),(Q('.8112'),'+'),(Q('.8113'),'-'),(Q(1),'-')]:
 assert signs(pin,pin)==sg*5
print('two simple exact fixed-q constant transitions, and no others')
