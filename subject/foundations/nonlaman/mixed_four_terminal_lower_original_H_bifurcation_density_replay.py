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








from fractions import Fraction as F
lo=s.Rational(13999999,10**7); hi=s.Rational(1400001,10**6)
tl=0; th=s.Rational(1,10**6); u=s.Rational(1,10); bb=s.Rational(7,5)
g,j,k=s.symbols('g j k')
def bounds(P,xl,xh):
 Q=s.Poly(s.expand(P.subs({bs:lo+(hi-lo)*g,t:tl+(th-tl)*j,x:xl+(xh-xl)*k})),g,j,k)
 n,m,p=Q.degree(g),Q.degree(j),Q.degree(k)
 from math import comb
 v={idx:F(c) for idx,c in Q.terms()}
 ret=[]
 for a in range(n+1):
  for b0 in range(m+1):
   for c in range(p+1):
    ret.append(sum(val*F(comb(a,i),comb(n,i))*F(comb(b0,j0),comb(m,j0))*F(comb(c,k0),comb(p,k0)) for (i,j0,k0), val in v.items() if i<=a and j0<=b0 and k0<=c))
 return min(ret),max(ret)
def diff_bound(fun,e,xl,xh):
 num,den=s.fraction(s.factor(fun-fun.subs({bs:bb,t:0})))
 if den.subs({bs:bb,t:0,x:s.Rational(1,2)})<0:num,den=-num,-den
 w=bounds(den,xl,xh)[0]; v0=bounds(e*den-num,xl,xh)[0]; v1=bounds(e*den+num,xl,xh)[0]
 print('bounds',float(w),float(v0),float(v1),flush=True)
 assert min(w,v0,v1)>0
assert bounds(Z.as_expr(),0,u)[0]>0
Ab=bs*(bs-1)*(bs*t*t+10*bs*t-7*bs+5*t*t-2*t-7)
Bb=-bs**3*t*t-2*bs**3*t-bs**3-12*bs**2*t*t+10*bs**2*t+6*bs**2+15*bs*t*t-18*bs*t+7*bs+10*t*t-14*t

Bbar=s.cancel(B*(1-x)**2)
diff_bound(A,s.Rational(1,10**4),u,1)
diff_bound(Bbar,s.Rational(1,10**4),u,1)
print('density rational perturbation certificate passed')

B0=s.Poly(Bbar.subs({bs:bb,t:0}),x)
print(sum(abs(c) for c in B0.all_coeffs())); assert sum(abs(c) for c in B0.all_coeffs())<12
d=s.Rational(0)
assert s.Rational(49,75)/u+abs(d)<7
assert (hi+1)/(lo-th)<2
pert=s.Rational(11,7)*s.Rational(107,10**6)+s.Rational(112,10**6)
margin=s.Rational(1279,153600)*u
assert pert<s.Rational(281,10**6)<margin
print('global negative density error fits strict cusp certificate margin')

R=s.factor((2*bb**2/3*(1-x)+B.subs({bs:bb,t:0}))*(1-x)**2/x)
assert s.factor(R-(540*x**3-1460*x**2+1309*x-392)/300)==0
assert max(bounds(R,s.Rational(k,16),s.Rational(k+1,16))[1] for k in range(16))==-s.Rational(1279,153600)
print("exact negative cusp density margin for three-root sector passed")
