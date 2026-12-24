import sympy as s
from sympy.polys.rings import ring
r=s.symbols('r');K=s.QQ.frac_field(r);R,y,E=ring('y,E',K)
rr=K.gens[0];sc=K.from_sympy
import sys
a=s.Rational(1);b=s.Rational(sys.argv[1]);c=b+2;P=1+sc((a+b)/(c-a))*rr;k0=sc((a+b)/2)*(1-rr)
def jet(i,j,sg):
 def mul(z,w):return R.from_dict({(a,b):h for (a,b),h in (z*w).items() if a<=i and b<=j})
 def bp(u,p):
  out=R.zero;z=R.one
  for n in range(i+j+1):
   out+=sc(s.binomial(p,n))*z;z=mul(z,u)
  return out
 kap=mul((b*(a+b)+a*y+E*y)*(1-rr)/(2*b),bp((y-E)/(2*b),-1))-k0
 q=s.Rational(-5,2) if sg=="C" else s.Rational(-3,2)
 F=mul(bp(-y*rr/(c-b),s.Rational(1,2)),bp((-E/(b-a)+E*y*rr/((b-a)*(c-a)))/P,s.Rational(1,2)))
 F=mul(F,bp((y-E)/(2*b),q))
 if sg=="C":F=mul(F,-(b*b-a*a+E*y)*(1-rr)**2/(2*b))
 else:F=-F/2
 out=[K.zero]*(i+j+2)
 for l in range(i+j+1):
  z=F.get((i,j),K.zero)/sc(s.factorial(l))
  if sg=="C":out[l]+=z
  else:out[l]+=(1+2*l)*z;out[l+1]+=2*k0*z
  F=mul(F,kap)
 return out
def coeffs(n):
 ts=[]
 for j,cf in [(n,-s.Rational(4*n*n+8*n+3,3)), (n+1,-(4+s.Rational(8,3)*n)*b*b*(n+1)), (n+2,-s.Rational(4,3)*b**4*(n+1)*(n+2))]:
  if j>0:ts.append((j-1,j,'C',cf))
 ts.append((n,n,'H',s.Rational(2,3)*b*b))
 if n>0:ts.append((n-1,n-1,'H',s.Rational(2,3)))
 V=[K.zero]*(2*n+5)
 for i,j,t,af in ts:
  for l,z in enumerate(jet(i,j,t)):V[l]+=sc(s.Rational(af))*z
 assert not V[-1]
 return [s.factor(x.as_expr()) for x in V[:-1]]


from math import comb
Q=s.Rational;p=s.Poly
def mean_bound(n):
 V=coeffs(n)
 w=(2*r-1)/3;N=48;M=32;k=(b+1)*(1-r)/2
 z=p(0,r,domain=s.QQ);l1=Q(0)
 for j,v in enumerate(V):
  if not v:continue
  for d in range(4):
   num=s.cancel(v*(1+r)**d)
   if not s.denom(num).has(r):break
  assert not s.denom(num).has(r)
  pn=p(num*Q(2,3)**d,r,domain=s.QQ);l1+=sum(abs(u) for u in pn.all_coeffs())
  B=sum(p(w,r,domain=s.QQ)**i*s.binomial(Q(1,2)-d,i) for i in range(N+1))
  G=sum(p(k,r,domain=s.QQ)**i/(s.factorial(i)*(i+j+1)) for i in range(M+1))
  z+=pn*B*G
 mean=sum(v*Q(comb(2*i,i),4**i) for (i,),v in z.terms())
 q=Q(1,3);assert q*Q(N+3,N+2)**2<Q(1,2)
 bt=2*(N+2)**2*q**(N+1);gt=Q(2)**(M+1)/s.factorial(M+1)/(1-Q(2)/(M+2))
 assert (1+q)/(1-q)**3<8
 err=l1*(8*bt+8*gt)
 return mean-err,mean+err
def value(n):
 lo,hi=mean_bound(n)
 fac=s.pi*s.sqrt(s.Rational(3,2))/((b-1)**s.Rational(3,2)*s.sqrt(b+1)*s.sqrt(2)*(2*b)**s.Rational(3,2))
 print('b,n, normalized endpoints and center R',b,n,float(lo),float(hi),float((lo+hi)*fac/2))
 return lo,hi
lo,hi=value(0)
spec={Q(2):(Q(5585206930952905,10**16), Q(5585206930952907,10**16)),
      Q(3):(Q(-14097217841537549,10**16), Q(-14097217841537545,10**16))}
if b in spec:
 low,high=spec[b]
 assert low<lo<=hi<high
left,right=Q(2565221098970,10**12),Q(2565221098971,10**12)
if b==left:
 assert lo>0
 lo1,hi1=value(1); assert hi1<-Q(1,10)
if b==right:assert hi<0

if b in (2,3):
 f=r*(1-r*r)
 if b==2: A=(30*r**3-207*r**2+220*r+233)/(48*(1+r));constant=(23-13*r)/48
 else: A=(5*r**3-21*r**2+18*r+20)/(2*(1+r));constant=1-3*r/2
 assert s.cancel((1+r)*coeffs(0)[0]-constant-f*s.diff(A,r)-A*f.diff(r)/2)==0
assert 2*(5*8000+120*128000+648*2048000+2000+6*48000)<3*10**9
assert 8*(3*10**9)*Q(1,10**12)==Q(3,125)<Q(1,10)
