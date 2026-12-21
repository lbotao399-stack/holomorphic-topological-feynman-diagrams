import sympy as s
from sympy.polys.rings import ring
r,Tau,bs=s.symbols('r tau b');K=s.QQ.frac_field(r,Tau,bs);R,y,E=ring('y,E',K)
rr=K.gens[0];sc=K.convert
a=K.one;b=K.gens[2];c=1/K.gens[1];P=1+sc((a+b)/(c-a))*rr;k0=sc((a+b)/2)*(1-rr)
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
  for l,z in enumerate(jet(i,j,t)):V[l]+=sc(af)*z
 assert not V[-1]
 return [s.factor(x.as_expr()) for x in V[:-1]]






x,t=s.symbols('x t');V=[s.factor(v.subs(Tau,t/bs)) for v in coeffs(0)]
L=(bs+bs*t-(bs+1)*t*x)/(bs-t);P=x*(1-x)*L
vv=[s.factor(s.cancel((1-t)*V[j].subs(r,1-x)*(2/(1+bs))**j*L/x**(j+1))) for j in range(4)]
d=lambda q:s.factor(s.diff(q,x)-q*s.diff(P,x)/(2*P))
A=s.factor(sum((-1)**j*s.factorial(j)*vv[j] for j in range(4)))
B=s.factor(x*(vv[1]-4*vv[2]+18*vv[3])+x*x*(-d(vv[2])+9*d(vv[3]))+x**3*d(d(vv[3])))
print("prek",flush=True)
D=s.factor(d(B)-A)
num,den=s.fraction(D)
print("den",den,flush=True)
Z=s.Poly(num,x,t)
print("degrees",Z.degree(x),Z.degree(t),flush=True)



J=[s.factor(sum(Z.coeff_monomial(x**i*t**j)*t**j*s.binomial(k,i)/s.binomial(6,i) for i in range(k+1) for j in range(4))) for k in range(7)]

P=[s.factor(J[1]/bs**3),s.factor(J[2]/bs**2),s.factor(J[3]/bs),s.factor(J[4]/(bs-1))]

from math import comb
from fractions import Fraction as F
h,y,u,v=s.symbols('h y u v')
def barray(expr,x0,x1):
 P0=s.Poly(s.cancel(expr),x0,x1)
 n,m=P0.degree(x0), P0.degree(x1)
 coeff={ij:F(z) for ij,z in P0.terms()}
 return [[sum((z*F(comb(i,k),comb(n,k))*F(comb(j,l),comb(m,l)) for (k,l),z in coeff.items() if k<=i and l<=j),F(0)) for j in range(m+1)]for i in range(n+1)]
def split1(a):
 z=[a]
 while len(z[-1])>1:z.append([(x+y)/2 for x,y in zip(z[-1],z[-1][1:])])
 return [q[0] for q in z],[q[-1] for q in z][::-1]
def split(a,axis):
 if axis==0:
  A,B=split(list(map(list,zip(*a))),1)
  return list(map(list,zip(*A))),list(map(list,zip(*B)))
 A,B=zip(*(split1(row) for row in a))
 return list(A),list(B)
def interval(a):return min(map(min,a)),max(map(max,a))
pairs=[(0,1),(2,1),(3,2)]
def audit(Q,limit=15):
 tasks=[(0,Q,())];done=0;depth=0;fail=[]
 while tasks:
  d,A,path=tasks.pop()
  R=[interval(a) for a in A]
  if all(R[i][0]>=0 or R[j][1]<=0 for i,j in pairs):
   done+=1;depth=max(depth,d);continue
  if d==limit:
   fail.append((path,R));continue
  z=[split(a,d%2) for a in A]
  for k in [0,1]:tasks.append((d+1,[a[k] for a in z],path+(k,)))
 return done,depth,fail
R=[s.factor(p.subs({bs:1+h,t:1-y})) for p in P]
for chart in [0,1]:
 if chart==0: QQ=[barray(s.cancel(z.subs(y,h*v).subs(h,s.Rational(53,100)*u)/(s.Rational(53,100)*u)**d),u,v) for z,d in zip(R,[1,2,3,3])]
 else: QQ=[barray(s.cancel(z.subs(h,y*v).subs(y,u)/u**d),u,v) for z,d in zip(R,[1,2,3,3])]
 result=audit(QQ)
 print(chart,result[:2],len(result[2]),str(result[2][:1])[:500],flush=True)

 assert not result[2]
 assert result[:2]==[(66,12),(10,6)][chart]
assert s.factor(J[0]+32*bs**4*(bs-1)*(t-1)*(t+1)**2)==0
assert s.factor(J[6]+15*(t-bs)**2*(bs-1)**3*(t-1))==0
p5=s.factor(J[5]/((t-bs)*(bs-1)**2*(t-1)))
assert s.factor(p5.subs(t,0)-bs*(15*bs-14))==0
assert s.factor(p5.subs(t,1)-(bs-1)*(21*bs-8))==0
print("all finite pins exact two-turn density certificate passed")
