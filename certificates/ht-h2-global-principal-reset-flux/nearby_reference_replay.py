from fractions import Fraction as F
import sympy as S
u,m,L=S.symbols('u m L',real=True); I=S.I
C=(1+u)**2+1; f=2-u-2*(1+u)/C+I*(2/C-1)
G=2/C-1;F0=2-u-2*(1+u)/C; gam=2*(1+u*u)/C
T=1+G*L;y=m*(1-L*L)/T;d=-m*L
a=u+I;b=-a/(1+a)
star=lambda x,y,z:a*b*x*y+a*x*z+b*y*z
Q=lambda A:S.cancel(A)==0
assert Q(f-(a*b-b)) and Q(F0-u*G-gam)
assert Q(S.diff(F0,u)-G+4/C**2) and Q(S.diff(G,u)+4*(1+u)/C**2)
assert Q(S.diff(y,u)+G.diff(u)*L*y/T)
A=gam*m*L*y
assert Q(star(m+d,y,m-d)+A)
W=gam*(1-y)-(u+I)*L*(1-G**2)/T
assert Q(star(1-m-d,1-y,1-m+d)-m*L*W)
assert F(2,100)+F(4,10000)<F(41,1000)
assert F(2)+F(2,100)<F(21,20)*(F(2)-F(41,1000))
assert (1+F(21,1000))/(1-F(21,1000))<F(105,100)
assert F(16)*F(5)*F(5,2)**6<F(20000)
assert F(16)*5*3*2**8<F(62000)
assert F(16)*2**10*F(5,2)**6<F(4100000)
M=12**20*14544
assert (20000+62000+4100000)*M<10**35
assert F(8*6,1287)*F(47997041003,10**12)>F(1,1000)
assert F(10**35)/F(9,1000)<2*10**37
assert 2*10**37*F(1,10**41)<F(1,1000)
print("PASS: nearby reference exact cuts, phase transport, Jacobian ratios, quantitative analytic margin")
import sys
if len(sys.argv)>1:
 rows={tuple(z[:-1]):z[-1] for z in (list(map(int,line.split())) for line in open(sys.argv[1]))}
 assert len(rows)==718 and sum(map(abs,rows.values()))==14544
 for (i,j,k,l,m,n,p,q,r,s),v in rows.items():
  assert (r,s)==(0,0) and p+q==8 and i+j+k+l+m+n==12
  assert i+j+k+2*p+q==l+m+n+2*q+p==18
  assert min(i+j+p,j+k+p,l+m+q,m+n+q)>=5
  assert rows[l,m,n,i,j,k,q,p,s,r]==v
