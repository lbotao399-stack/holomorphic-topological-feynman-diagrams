#!/usr/bin/env python3
from sympy import symbols, Rational as Q, Integer as Z, integrate, expand
s,h=symbols('s h', real=True)
zero,one,two,three=map(Z,range(4))
def at(f,l,u):
 return expand(integrate(f,s).subs(s,u)-integrate(f,s).subs(s,l))
def piece(L,U,mid,f):
 if U.subs(h,mid)<=L.subs(h,mid):return zero
 return at(f,L,U)
def times_slice(L,U,mid,f):
 return sum(piece(max((L,a),key=lambda x:x.subs(h,mid)),min((U,b),key=lambda x:x.subs(h,mid)),mid,f*j)
            for a,b,j in [(zero,one,s),(one,two,2-s)])
# q1+q2≥2q3 implies 0<q3<s/2, with s=q1+q2.
for a,b in zip([zero,one,Q(3,2),two],[one,Q(3,2),two,three]):
 mid=(a+b)/2
 F=expand(times_slice(zero,2*h/3,mid,s/2)+times_slice(2*h/3,h,mid,h-s))
 print('support 3 clipped',a,b,F)
 if a==0:assert expand(F-5*h**3/54)==0
 if b==3:assert expand(F-(Q(1,2)-2*(3-h)**3/27))==0
# Convex non-affine intersection: d>=-s/2 and d>=-(2-s)/2.
# Conditional interval of d on each exact s piece; jacobian dq1dq2=ds dd/2.
d=symbols('d')
for L,U,H in [(zero,one,s),(one,two,2-s)]:
 whole=integrate(Q(1,2),(d,-H,H))
 clipped=integrate(Q(1,2),(d,-H/2,H))
 assert expand(clipped-Q(3,4)*whole)==0
 assert expand(at(clipped,L,h)-Q(3,4)*at(whole,L,h))==0
 print('support 2 convex clipped piece',L,U,expand(at(clipped,L,h)))
print('All exact symbolic certificates pass.')
