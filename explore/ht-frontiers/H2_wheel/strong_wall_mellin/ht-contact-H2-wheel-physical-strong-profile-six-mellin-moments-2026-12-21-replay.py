import sympy as S
s,t=S.symbols('s t',positive=True)
R=2355*s**7+4120*s**5+1701*s**3-160*s-120/s
P=2355*s**8+4905*s**6+2865*s**4+315*s**2
J=120*(1+1/s**2)

wanted=[(S.Rational(12379,1819125),-S.Rational(256,24255)),(-S.Rational(923,606375),S.Rational(256,121275)),(S.Rational(1933,67375),-S.Rational(5024,121275)),(-S.Rational(204661,1819125),S.Rational(1312,8085)),(S.Rational(507611,1819125),-S.Rational(6976,17325)),(-S.Rational(1015841,1819125),S.Rational(3904,4851))]
for w in range(-2,4):
 p=S.cancel(2*s**(2*w+3)/(1+s*s)**6)
 A=S.integrate(S.cancel(t**(w+1)*(P+J).subs(s,S.sqrt(t))/(1+t)**6),t).subs(t,s*s)
 Ag=A.subs({l:0 for l in A.atoms(S.log)})
 Al=S.expand(A-Ag)
 print(w,'logs',Al,flush=True)
 prim0=S.integrate(S.apart(S.cancel(p*R-Ag/(1+s*s)),s),s)
 prim1=S.integrate(S.cancel(-t**(w+1)*P.subs(s,S.sqrt(t))/(2*(1+t)**6)),t).subs(t,s*s)
 assert S.cancel(S.diff(A,s)-p*(P+J))==0
 assert S.cancel(S.diff(prim0,s)-p*R+Ag/(1+s*s))==0
 assert S.cancel(S.diff(prim1,s)+p*P/2)==0
 ex=A*S.atan(s)+prim0+S.pi*prim1
 L0=S.limit(ex,s,0,dir='+');L1=S.limit(ex,s,S.oo)
 print('finite terms',L0,L1,flush=True)
 val=(S.cancel((L1-L0)*32/(1819125*S.pi)),S.cancel(-Al.coeff(S.log(1+s*s))*32/1819125))
 assert val==wanted[w+2]
 assert Al-Al.coeff(S.log(1+s*s))*S.log(1+s*s)-Al.coeff(S.log(s))*S.log(s)==0
 from fractions import Fraction as F
 a,b=map(F,val);lo=F(69314718,10**8);hi=F(69314719,10**8)
 z=F(1,3);L=2*sum(z**(2*j+1)/F(2*j+1) for j in range(14));U=L+2*z**29/(29*(1-z*z))
 assert lo<L<U<hi
 assert a+b*(hi if b>0 else lo)<0
 print('KAPPA',w,val,flush=True)
print('all six strong profile integer moments exact and strictly negative')
