import sympy as s
b,t,h,u,z,k=s.symbols('b t h u z k')
R=s.Rational
A=b*(b-1)*(b*t*t+10*b*t-7*b+5*t*t-2*t-7)
B=-b**3*t*t-2*b**3*t-b**3-12*b*b*t*t+10*b*b*t+6*b*b+15*b*t*t-18*b*t+7*b+10*t*t-14*t
T=1-h/3-h*h/8
subst={b:1+h,t:T}
a=s.cancel(A.subs(subst)/h**2); p=s.cancel(B.subs(subst)/h**2)
q=s.cancel(((b+1)*t/(b*(1+t))).subs(subst))
W=13*k*k*(z*z-1)+k*(-31*z*z+42*z-5)+12*z*z-21*z+6
def bern(P):
 v=s.Poly(P.subs(h,R(2,5)*u),u);D=v.degree()
 return [s.factor(sum(v.nth(j)*s.binomial(i,j)/s.binomial(D,j)
                      for j in range(i+1))) for i in range(D+1)]
def rational_sign(P,sign):
 n,d=s.fraction(s.cancel(P))
 if max(bern(d))<0:n,d=-n,-d
 assert min(bern(d))>0
 m=min(bern(sign*n));assert m>0
 return m
print('B/h^2 positive',rational_sign(p,1))
print('candidate elliptic ratio <.9h',rational_sign((q*a+p-R(9,10)*h*p)/h,-1))
print('(1-q)/h >1/3',rational_sign((1-q)/h-R(1,3),1))
print('K2 negative on lower rail',rational_sign(W.subs({z:1/(1+h),k:T/(1+T)})/h**2,-1))
assert R(81,100)*R(2,5)<R(1,3)
# Upper crossing is strictly later than this common witness by t_C^+>4/5.
K0=R(4,9)
f=s.Poly(W.subs(k,K0),z)
assert f.eval(R(2,3))==R(4,729)
assert max(f.diff().eval(0),f.diff().eval(R(2,3)))<0
print('complete exact lower-negative and upper-positive K2 constant-curve signs')
