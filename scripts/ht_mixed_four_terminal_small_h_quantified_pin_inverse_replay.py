import sympy as s
from fractions import Fraction as Q
from math import comb
a,d,g=s.symbols('a d g')
F=6*d**2*a**3-28*d**2*a**2+38*d**2*a-12*d**2-5*d*a**2+13*d*a-4*d+g*(-6*d**2*a**3+28*d**2*a**2-34*d**2*a+12*d**2+5*d*a**2-19*d*a+14*d+a-2)-a+1
R=s.Rational
def log_bounds(n):
 n=Q(n);m=0
 while n>=2:n/=2;m+=1
 while n<1:n*=2;m-=1
 def series(v):
  u=(v-1)/(v+1)
  p=sum(2*u**(2*j+1)/Q(2*j+1) for j in range(40))
  return p,p+2*u**81/(81*(1-u*u))
 a,b=series(n);c,d=series(Q(2))
 return (a+m*c,b+m*d) if m>=0 else (a+m*d,b+m*c)
def gamma_lower(eps):
 return 2/(log_bounds(16/eps)[1]+eps)-eps/(1-eps)
def gamma_upper(eps):
 q=1-eps;L=log_bounds(16/eps)[0];M=log_bounds(1/eps)[1]
 K=L-eps*(3+M);E=2+eps*(2/q+M/2)
 return (E/K-eps)/q
a_max=R(1,40);d_min=R(1,6);d_max=R(13,50)
e_max=Q(19,1000)
G=Q(31,100)
assert gamma_upper(e_max)<G
assert log_bounds(4/e_max)[0]>Q(534,100)
# π < 22/7, derivative bound under epsilon >=.66*a
assert Q(22,7)/(Q(66,100)*Q(534,100)**2)<Q(17,100)
def bcoef(P,boxes):
 P=s.Poly(P,a,d,g)
 for u,(l,h) in zip(P.gens,boxes):P=s.Poly(P.as_expr().subs(u,l+(h-l)*u),a,d,g)
 dd=tuple(P.degree(u) for u in P.gens)
 coeff=P.as_dict()
 from itertools import product
 return [sum(c*R(comb(I,i)*comb(J,j)*comb(K,k),comb(dd[0],i)*comb(dd[1],j)*comb(dd[2],k)) for (i,j,k),c in coeff.items() if i<=I and j<=J and k<=K) for I,J,K in product(*(range(v+1) for v in dd))]
box=((0,a_max),(d_min,d_max),(0,R(G)))
assert max(bcoef(s.diff(F,d),box))<-2
mB=min(bcoef(s.diff(F,g),box));MB=max(bcoef(s.diff(F,g),box))
print('F_gamma range',mB,MB,flush=True)
assert 0<mB and MB<R(13,5)
assert min(bcoef(s.diff(F,d),box))>-11
assert max(bcoef(F.subs(d,d_max),box))<0
assert min(bcoef(F.subs(d,d_min)-2*g/3,box))>=0
# alpha <= .001 case: gamma >= 5 sqrt(alpha). Verify at alpha=.001
a1=Q(1,1000);e1=Q(33,50)*a1
# sqrt(a1) < 4/125. e1/(1-e1) <= a1.
assert (2/(log_bounds(16/e1)[1]+e1)) > (5+Q(4,125))*Q(4,125)
# min derivative F_D >= -11 yields D >= 1/6 + .30 sqrt(alpha) in 0<=F<=alpha/2.
assert Q(2,3)*5-Q(1,2)*Q(4,125)>11*Q(3,10)
# Direct conservative s0 bound below.
assert Q(3,32)/Q(13,50)*(Q(18,5)/Q(4,125)-3)>39
def s0(a,d):
 return Q(3,32)*((12-2/d)/a-12+1/d+a*(26*d-36)-13*d*a*a)
Ffix=[s.Poly(F,a) for _ in [0]][0]
from functools import lru_cache
@lru_cache(None)
def U(a0,a1,dl,g0):
 coeff=list(s.Poly(F.subs({d:R(dl),g:R(g0)})-a/2,a).all_coeffs())[::-1]
 z=len(coeff)-1
 out=[sum(coeff[i]*comb(i,j)*a0**(i-j)*(a1-a0)**j for i in range(j,z+1)) for j in range(z+1)]
 return min(sum(out[i]*R(comb(j,i),comb(z,i)) for i in range(j+1)) for j in range(z+1))
panels=[Q(i,1000) for i in range(1,26)]
low=1000
for al,ah in zip(panels,panels[1:]):
 # outward lower bound at left endpoint for gamma(alpha,D) across the band
 G0=Q(int(100000*gamma_lower(al*Q(33,50))),100000)
 # seek exact convenient d inequality, never rely on unverified sampling
 best=Q(1,6)
 for j in range(167,261):
  dl=Q(j,1000)
  if U(R(al),R(ah),dl,G0)>0:best=dl
  else:break
 ss=s0(ah,best);low=min(low,ss)
 print(float(al),float(ah),float(G0),float(best),float(ss),flush=True)
print('minimum S0',low,float(low),flush=True)

assert low>Q(229,20)  # 11.45
assert gamma_lower(Q(33,50000))>Q(19,100)
emin=Q(19,1000)
assert log_bounds(16/emin)[0]-emin*(3+log_bounds(1/emin)[1])>Q(13,2)
assert 32*Q(9,5)*Q(13,50)*Q(19,25)/(Q(79,40)*Q(13,2)*3)<Q(3,10)
assert (Q(27,4)+Q(1,400))/(4*Q(229,20))<Q(3,20)
