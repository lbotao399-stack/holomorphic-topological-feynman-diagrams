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

def K_E(eps):
 LL,LU=log_bounds(16/eps);q=1-eps
 c=Q(1);r=Q(0);KA=KB=EA=EB=Q(0);H=10
 for n in range(H+1):
  KA+=c;KB-=c*r
  EA+=(eps-2*q*n)*c
  EB+=((2*q*n-eps)*r+2*q)*c
  c*=eps*Q((2*n+1)**2,4*(n+1)**2)
  r+=Q(2,(2*n+1)*(n+1))
 tail=4*(LU+10)*(H+3)*eps**(H+1)/(1-eps)**2
 return (KA*LL+KB-tail,KA*LU+KB+tail),(min(EA*LL,EA*LU)+EB-tail,max(EA*LL,EA*LU)+EB+tail)
def gamma_sharp(eps):
 (a,b),(c,d)=K_E(eps)
 return (c/b-eps)/(1-eps)
def Unew(al,ah,dl,G0):
 coeff=list(s.Poly(F.subs({d:R(dl),g:R(G0)})-a/5,a).all_coeffs())[::-1]
 z=len(coeff)-1
 out=[sum(coeff[i]*comb(i,j)*al**(i-j)*(ah-al)**j for i in range(j,z+1)) for j in range(z+1)]
 return min(sum(out[i]*R(comb(j,i),comb(z,i)) for i in range(j+1)) for j in range(z+1))

t=Q(99615,100000); k=t/(1+t); beta=1-2*k
zl,zh=Q(991046,1000000),Q(991054,1000000)
al,ah=1-zh,1-zl
dl,dh=beta/ah,beta/al
el,eh=1-(1+zh)*k,1-(1+zl)*k
(Kl,Ku),(El,Eu)=K_E(el)
L=(El/Ku-el)/(1-el)
(Klh,Kuh),(Elh,Euh)=K_E(eh)
U=(Euh/Klh-eh)/(1-eh)
assert 0<al<ah<Q(1,100) and Q(1,6)<dl<dh<Q(13,50)
num=s.cancel(a*a*F.subs(d,R(beta)/a))
bb=bcoef(num,((R(al),R(ah)),(0,1),(R(L),R(U))))
fl=Q(min(bb))/ah**2;fu=Q(max(bb))/al**2
assert 0<fl<fu<al/2
SL,SU=s0(ah,dl),s0(al,dh)
assert SU<36
chi=6*Ku*2*fu/(32*Q(7,4)*dl*el)
print('a,d,gamma, F, s0, chi upper',*(list(map(float,[al,ah,dl,dh,L,U,fl,fu,SL,SU,chi]))),flush=True)
assert fu<al/2 # phase height bound excludes every chi>=1 zero in this rail
assert SU<Q('30.4221') and Q('30.4721')<Q(3,2)*SL
print('whole t=.99615 terminal tube inside quantified endpoint pin/phase fence')

