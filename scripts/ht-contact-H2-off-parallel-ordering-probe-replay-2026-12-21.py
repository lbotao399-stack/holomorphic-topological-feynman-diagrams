import sympy as S
B=lambda a,b:S.gamma(a)*S.gamma(b)/S.gamma(a+b)
# Independent direct Gaussian Wick audit before using any factored conditional expectation.
z1,z2,b1,b2,u=S.symbols('z1 z2 b1 b2 u')
Y1,Y2,B1,B2,U=S.symbols('Y1 Y2 B1 B2 U')
g1,g2,h1,h2,e=S.symbols('g1 g2 h1 h2 e')
t,C=S.symbols('t C',positive=True)
qz=[Y1-z1,Y2-z2];qb=[B1-b1,B2-b2];qu=U-u
Delta=(U*b2-u*B2)/2
def wick(P):
 f=P.subs({z1:t*Y1+g1,z2:t*Y2+g2,b1:t*B1+h1,b2:t*B2+h2,u:t*U+e},simultaneous=True)
 ans={}
 for (i,j,k,l,m),v in S.Poly(S.expand(f),g1,g2,h1,h2,e).terms():
  if i!=k or j!=l or m%2:continue
  n=i+j+m//2
  ans[n]=ans.get(n,0)+v*S.factorial(i)*S.factorial(j)*S.factorial2(m-1)/2**(m//2)
 return {n:S.factor(v) for n,v in ans.items() if v!=0}
mom=wick(qu*Delta*z1*b1*z2)
want=(t*t*Y1*B1+1/C)*((1-t)*U**2+t*Y2*B2/2)/(2*C)
assert S.expand(sum(v/C**n for n,v in mom.items())-want)==0
G=S.pi**S.Rational(5,2)/(2*S.gamma(S.Rational(5,2))*S.gamma(3))
vals=[B(3,S.Rational(3,2)),B(4,S.Rational(1,2))/2,B(2,S.Rational(5,2)),B(3,S.Rational(3,2))/2]
assert vals==[S.Rational(16,105),S.Rational(16,35),S.Rational(4,35),S.Rational(8,105)]
M=S.factor(G*(vals[0]*S.Rational(2,35)+vals[1]*S.Rational(4,35)+vals[2]*S.Rational(1,5)+vals[3]*S.Rational(2,5)))
assert M==4*S.pi**2/105
res=S.factor(M*4096*S.pi**S.Rational(45,2)/15)
assert res==16384*S.pi**S.Rational(49,2)/1575
parallel=65536*S.pi**S.Rational(49,2)/7875
assert S.cancel(res/parallel)==S.Rational(5,4)
def graph(p):
 return [(0,1),(0,3),(3,2),(2,4),(4,1),(2,5),(5,1),
         (0,7),(7,6),(6,8),(8,p),(6,9),(9,p)]
def invariant(es):
 ds=[sum(i in e for e in es) for i in range(10)]
 return sorted(tuple(sorted((ds[i],ds[j]))) for i,j in es if min(ds[i],ds[j])>2)
assert invariant(graph(2))==[(3,3)]
assert invariant(graph(1))==[(3,5)]
# Independent checks of grouped endpoint divisibility for assorted balanced angular factors.
MX=[u**2+2*b1*z1,2*b1*z2,2*b2*z1,u**2+2*b2*z2]
MQ=[qu**2+2*qb[0]*qz[0],2*qb[0]*qz[1],2*qb[1]*qz[0],qu**2+2*qb[1]*qz[1]]
for (m,n) in [(0,0),(1,0),(0,1),(1,1),(2,1),(1,2),(2,2)]:
 for e0 in [0,1,2]:
  poly=qu*Delta*z2*S.prod(MX[(e0+i)%4] for i in range(m))*S.prod(MQ[(3-e0+i)%4] for i in range(n))
  for ell,F in wick(poly).items():
   assert m+n+2-ell>0
   lo=max(0,2*m+2-2*ell);hi=max(0,2*n+2-2*ell)
   assert not S.denom(S.cancel(F/(t**lo*(1-t)**hi))).has(t),(m,n,e0,ell,F,lo,hi)
   assert ell-m+lo>-1 and S.Rational(ell-n)-S.Rational(3,2)+hi>-1
print('Exact off-parallel contact',res,'; inequivalent graph, ratio 5/4, and 21 finite-closure shape examples checked')

# Ordering-sensitive closure with an extra traceless angular channel on 0,y.
from fractions import Fraction as F
Y1,Y2,T,R=S.symbols('Y1 Y2 T R')
Jxy=S.pi**2/3*(vals[0]*Y1*T/R**2+vals[1]*Y1*Y2/R**2+vals[2]*T/R+vals[3]*Y2/R)
delta=(Y1-Y2)/R
assert S.cancel(Jxy-Jxy.xreplace({Y1:Y2,Y2:Y1})-8*S.pi**2*delta*(2*T/R-1)/315)==0
moment=2*(S.rf(1,2)-1)/S.rf(S.Rational(5,2),2)
momentT=2*S.Rational(1,2)*(S.rf(1,2)-1)/S.rf(S.Rational(5,2),3)
assert moment==S.Rational(8,35) and momentT==S.Rational(8,315)
assert 2*momentT-moment==-S.Rational(8,45)
close=-4*S.pi**S.Rational(5,2)
ordered=S.cancel((-1024*S.pi**20/15)*(8*S.pi**2/315)*(64*S.pi**11/15)*close*(2*momentT-moment))
assert ordered==-S.Rational(2**24,3189375)*S.pi**S.Rational(71,2)
assert 2*19+1==3*13 and 19-13==6
print('Exact L6 color-order difference',ordered)
