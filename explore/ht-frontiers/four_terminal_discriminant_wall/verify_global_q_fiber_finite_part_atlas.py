
import sympy as s
z,q,m,y=s.symbols('z q m y')
b,t=s.symbols('b t')
A=b*(b-1)*(b*t*t+10*b*t-7*b+5*t*t-2*t-7)
B=-b**3*t*t-2*b**3*t-b**3-12*b*b*t*t+10*b*b*t+6*b*b+15*b*t*t-18*b*t+7*b+10*t*t-14*t
A1,B1=[s.factor(s.cancel(-v.subs({b:1/z,t:q/(1+z-q)})*z**3*(1+z-q)**2)) for v in (A,B)]
P=s.expand(A1+m*B1)

from fractions import Fraction as Q
def bez(expr,n):
 ex=s.Poly(expr,y)
 return [s.factor(sum(ex.nth(j)*s.binomial(k,j)/s.binomial(n,j) for j in range(k+1))) for k in range(n+1)]
low=bez(P.subs(z,y),4)
high=bez(P.subs(z,2*q-1+2*(1-q)*y),4)
targetlo=[
 16*q*q-24*q+7+m,
 s.Rational(3,2)*(2*q-1)*(4*q-7)+q*(8*q+1)*m/2,
 2*(4*q*q-13*q+7)+4*(q*q+5*q-3)*m/3,
 2*(1-q)*(7-2*q-(8-7*q)*m),
 -48*(1-q)**2*m]
targethi=[
 16*q*q*(1-q)**2*(2*q*m-1),
 4*q*(1-q)**2*(3*(2*q-1)-(12*q*q-7*q-2)*m),
 8*q*(1-q)**2*(9-(28*q-13)*m)/3,
 4*(1-q)**2*(7-2*q-(17*q-4)*m),
 -48*(1-q)**2*m]
assert all(s.expand(a-b)==0 for a,b in zip(low,targetlo))
assert all(s.expand(a-b)==0 for a,b in zip(high,targethi))
assert s.expand(3*(2*q-1)-(12*q*q-7*q-2)-(1-q)*(12*q-1))==0
p=s.expand(9*(17*q-4)-(7-2*q)*(28*q-13)); assert s.discriminant(p,q)<0 and s.Poly(p,q).LC()>0
def moment(t):
 a=Q(1);K=M=Q(0)
 for j in range(180):
  K+=a;M+=a*Q(2*j+1,2*j+2);a*=t*Q(2*j+1,2*j+2)**2
 tail=a/(1-t)
 return M/(K+tail),(M+tail)/K
def f(t):
 lo,hi=moment(t);y=16*t*t-24*t+7
 return y+lo,y+hi
a,b=Q(0),Q(1,2)
for _ in range(26):
 c=(a+b)/2;l,h=f(c)
 if l>0:a=c
 elif h<0:b=c
 else:raise AssertionError
print('large-ratio C endpoint threshold exact bracket:',a,b,float(a),float(b))
lo,hi=a,b
assert lo>Q('.44') and hi<Q('.48')
assert f(lo)[0]>0>f(hi)[1]
assert 16-24+Q(1,4)<0
print('global physical fixed-q Bernstein sign classification checks')
Qp=s.factor(P.subs(z,2*q-1+2*(1-q)*y)/(4*(1-q)**2))
P0=s.factor(Qp.subs(q,1))
print('q=1 normalized limit',P0,flush=True)
dy=s.diff(Qp,y).subs({q:1,y:s.Rational(1,4),m:1})
dm=s.diff(Qp,m).subs({q:1,y:s.Rational(1,4),m:1})
dq=s.diff(Qp,q).subs({q:1,y:s.Rational(1,4),m:1})
assert (dy,dm,dq)==(-16,-s.Rational(3,2),-s.Rational(21,4))
print('at upper corner derivatives',dy,dm,dq,'slope to (1-m)',s.factor(dm/dy),flush=True)
dz=s.diff(P,z).subs({q:0,z:s.Rational(5,7),m:s.Rational(1,2)})
dq=(s.diff(P,q)+s.diff(P,m)/16).subs({q:0,z:s.Rational(5,7),m:s.Rational(1,2)})
assert s.factor(-dq/dz)==s.Rational(17,378)
print('small q slope',s.factor(-dq/dz),flush=True)
