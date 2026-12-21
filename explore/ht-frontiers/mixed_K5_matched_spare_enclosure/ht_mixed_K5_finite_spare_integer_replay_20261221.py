#!/usr/bin/env python3
"""Independent standard-library directed fixed-point replay, no floating point."""
from fractions import Fraction
from math import isqrt
S=10**36
def ceil(a,b):
    assert b>0
    return -((-a)//b)
class I:
    def __init__(self,l,h):
        assert l<=h
        self.l,self.h=l,h
    def __add__(a,b):
        b=Q(b)
        return I(a.l+b.l,a.h+b.h)
    __radd__=__add__
    def __neg__(a):
        return I(-a.h,-a.l)
    def __sub__(a,b):
        return a+-Q(b)
    def __rsub__(a,b):
        return Q(b)+-a
    def __mul__(a,b):
        b=Q(b)
        z=[a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h]
        return I(min(z)//S,ceil(max(z),S))
    __rmul__=__mul__
    def inv(a):
        assert a.l>0
        return I(S*S//a.h,ceil(S*S,a.l))
    def __truediv__(a,b):
        return a*Q(b).inv()
    def __rtruediv__(a,b):
        return Q(b)*a.inv()
    def __pow__(a,n):
        b=Q(1)
        for j in range(n):b=b*a
        return b
def Q(x):
    if isinstance(x,I):return x
    x=Fraction(x)
    return I(x.numerator*S//x.denominator,ceil(x.numerator*S,x.denominator))
def root(a):
    assert a.l>=0
    v=isqrt(a.h*S)
    return I(isqrt(a.l*S),v+(v*v<a.h*S))
def fourth(a,n=1):
    return root(root(a))**n
pi=I(Q('3.141592653589793').l,Q('3.141592653589794').h)
s2=root(Q(2));s3=root(Q(3))
def logInv(a):
    v=(1-a)/(1+a);p=v;ans=Q(0)
    assert 0<=v.l<=v.h<S
    for k in range(256):
        ans=ans+p/(2*k+1)
        p=p*v*v
    return 2*ans+I(0,(2*p/(513*(1-v*v))).h)
def expCap(x):
    assert 0<=x.l<=x.h<=S
    t=z=Q(1)
    for k in range(1,19):
        t=t*x/k;z=z+t
    return z+I(0,((t*x/19)/(1-x/20)).h)
def upper(h,eta,d):
    B=Q('.01364105648458025')
    K=Q('.15372523759298970')
    pref=128*root(pi);bb=root(1-h*h)
    far=(1+s3+pi/2)/(2*pi)
    A=1/(2*s2); C=root(2/s3)/(2*s2); E=far/s2
    hr=h*root(h); h25=hr*h
    M=A*h+2*C*hr/3+E*h*h/2
    W=2*A*h25/5+C*h**3/3+2*E*h25*h/7
    kw=(3/(2*eta)-2+eta/2-logInv(eta))/s2
    S0=Q('1/4')
    coef=[Q('1/2'),fourth(2/s3)/2,far]
    lp=Q(0); powers=[0,1,4]
    for a,k in zip(coef,powers):
        alpha=Q(2)+Q(k)/4
        z=fourth(eta,8+k)/alpha
        term=z*(logInv(S0)+coef[0]*(logInv(eta/S0)+1/alpha))
        for b,j in zip(coef[1:],powers[1:]):
            beta=Q(j)/4; ep=fourth(eta,j)
            term=term+b*z*((fourth(S0,j)-ep)/beta+ep/(alpha+beta))
        lp=lp+a*term
    low=pref*M*(pi*s2*lp/4+(eta*eta/2-eta**4/4)/(s2*pi))
    c0=1/(2*(1+bb*(1-d*d/2)));kappa=bb*(1-d*d/12)
    r0=(h/eta)**2
    L=1/((1-2*r0)*(1-2*r0/(1-2*r0)**2))
    slope=(expCap(3*d/(16*eta))**8/(1-d)-1)/d
    tilt=1+slope*h/(pi*root(kappa))
    main=pref*B*h*root(c0)/(2*root(kappa))*L*root(L)*tilt*pi/(4*(1-r0))
    ca=1/(2*(1+bb/2));c5=1/(2*(1-s3/2));ka=bb*(1-pi*pi/108)
    ann=pref*K*(2/pi)*fourth(ca,5)*fourth(1/ka,5)*c5*4/(3*d*root(d))*2*h25/5
    flank=pref*fourth(Q('1/2'))*2*s2*kw*fourth(Q(3),3)*h**3/3
    opp=pref*2*s2*kw*W
    return sum((low,main,ann,flank,opp),Q(0))
def lower(h,eta):
    B=Q('.01346777840468524'); a=(h/eta)**2;c=2/(1+root(1-h*h))
    K=B-eta*eta*(logInv(eta)+Q('1/2'))/4
    angular=h*pi/(2*c*root(c))-h**4/6-(1+3/(2*eta))*h*h/(2*c)
    L=1/(1+2*a)
    return 128*root(pi)*K*L*root(L)*pi/4*(1-a/4)*angular/(2*pi)
def show(x,hi):
    n=18; d=10**n
    a=ceil(x.h*d,S) if hi else x.l*d//S
    return f'{a//d}.{a%d:018d}'
for h,eta,d,elo in [('1/1000','.030','.045','.018'),('1/2000','.024','.034','.013')]:
    l=lower(Q(h),Q(elo));u=upper(Q(h),Q(eta),Q(d))
    assert 0<l.l<u.h
    print(f'h={h}: [{show(l,False)},{show(u,True)}]')
