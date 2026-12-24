# Directed integer interval certificate; no external dependency.
from math import isqrt
from fractions import Fraction as Q
S=10**12
class I:
    def __init__(self,l,h=None): self.l=l; self.h=l if h is None else h
    def __add__(self,b):
        if not isinstance(b,I):b=C(b)
        return I(self.l+b.l,self.h+b.h)
    __radd__=__add__
    def __neg__(self):return I(-self.h,-self.l)
    def __sub__(self,b):
        if not isinstance(b,I):b=C(b)
        return self+-b
    def __rsub__(self,b):return C(b)+-self
    def __mul__(self,b):
        if not isinstance(b,I):b=C(b)
        p=[i*j for i in (self.l,self.h) for j in (b.l,b.h)]
        return I(min(p)//S,-((-max(p))//S))
    __rmul__=__mul__
    def __truediv__(self,b):
        if not isinstance(b,I):b=C(b)
        assert b.l>0
        return self*I(S*S//b.h,-((-S*S)//b.l))
    def sq(self):
        h=max(self.l*self.l,self.h*self.h)
        l=0 if self.l<=0<=self.h else min(self.l*self.l,self.h*self.h)
        return I(l//S,-((-h)//S))
    def sqrt(self):
        assert self.l>=0
        a=isqrt(S*self.l); b=isqrt(S*self.h)
        return I(a,b+(b*b<S*self.h))
    def clip(self,l,h):
        assert max(self.l,l)<=min(self.h,h)
        return I(max(self.l,l),min(self.h,h))
def C(a):return I(a*S)
from functools import lru_cache
import sys
from math import factorial
def R(a,b=1):return I(a*S//b,-((-a*S)//b))
def pw(i,n):
    p=C(1)
    for _ in range(n):p=p*i
    return p
PI=I(3141592653589,3141592653590) # verified by rational Machin bracket below
LOG2=I(693147180559,693147180560) # verified by atanh series below
def qatan(k,n):
    a=sum((Q((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(n)),Q())
    b=a+Q((-1)**n,(2*n+1)*k**(2*n+1))
    return min(a,b),max(a,b)
aa,bb=qatan(5,18); cc,dd=qatan(239,8)
assert Q(PI.l,S)<16*aa-4*dd<16*bb-4*cc<Q(PI.h,S)
a=2*sum((Q(1,(2*i+1)*3**(2*i+1)) for i in range(18)),Q())
b=a+Q(2,37*3**37)*Q(9,8)
assert Q(LOG2.l,S)<a<b<Q(LOG2.h,S)
@lru_cache(maxsize=4096)
def logpoint(z):
    assert z>0
    z2=S; j=0
    while z<z2:z*=2;j-=1
    while z>=2*z2:z2*=2;j+=1
    v=I((z-z2)*S//(z+z2),-((-(z-z2)*S)//(z+z2)))
    v2=v.sq(); p=v; l=C(0)
    for k in range(12):
        l=l+p*(2*R(1,2*k+1))
        p=p*v2
    hi=l+(2*p)/(25*(1-v2))
    return (I(l.l,hi.h)+j*LOG2)
def LOG(x):
    return I(logpoint(x.l).l,logpoint(x.h).h)
def COS(i,n):
    if 2*i>n:return -COS(n-i,n)
    xx=PI*R(i,n); q=xx.sq(); p=C(1); z=C(0)
    for k in range(11):
        z=z+(-1)**k*p*R(1,factorial(2*k))
        p=p*q
    q=z-p*R(1,factorial(22))
    return I(q.l,z.h).clip(-S,S)
rho=I(855061185350,855061185360)
def P(r):return 822+1175*r-985*r*r-1770*r*r*r
assert P(Q(rho.l,S))>0>P(Q(rho.h,S))
def shape(t,c,large_y):
    T=1+t
    d=((1-t).sq()+2*t*(1-c)).sqrt().clip(0,T.h)
    E=(T+d).clip(2*S,4*S)
    lam=(2*d/E).clip(0,S)
    x=(1-lam).sqrt()
    x2=x.sq(); x4=x2.sq()
    p=5*x4+2*x*x2+2*x2+2*x+5
    q=5*x4-2*x2+5
    l1=LOG(1+x)
    # Z=-(1-x)^2 log(1-x^2), bounded at the endpoint by x²(1-x)/(1+x).
    cap=(x2*(1-x)/(1+x)).h
    if lam.l:
        r=-(1-x).sq()*LOG(lam)
        Z=r.clip(0,cap)
    else:
        Z=I(0,cap)
    K=(4*(1+x2)*q*LOG2-16*x*(1+x4)*l1+p*Z-(x4*x2+15*x4+51*x2+53))/768
    F=(1+x2)*LOG2-(3+x2)/4-x*l1+Z/4
    if large_y:Rho=rho
    elif t.h<=rho.l:Rho=C(1)
    elif t.l==0:Rho=I(rho.l,S)
    else:
        q=rho/t
        Rho=I(min(S,q.l),min(S,q.h))
    Wlog=LOG(E*Rho)-R(1,7)
    y,u=(C(1),t) if large_y else (t,C(1))
    W=(-835*y.sq()+29*u.sq()+798*t*c)/2352
    V=E*F-T*Wlog/2
    G=pw(E,3)*K-T*(3*d.sq()+2*T.sq())*Wlog/96
    # R_lam series, tail is bounded by q^(N+1)/(2N+3).
    q=(1-lam).clip(0,S)
    ps=C(1); rr=C(0); N=8
    for i in range(N+1):
        rr=rr+ps*R(2,(2*i+1)*(2*i+3))
        ps=ps*q
    rr=I(rr.l,(rr+ps/(2*N+3)).h)
    H=t.sq()*(1-c.sq().clip(0,S))
    if d.l:
        q=H/d
        D=q.clip(0,d.h)
    else:D=I(0,d.h)
    X=-(T-d).clip(0,T.h)*rr*D/(12*E)
    return (G+X+W*V)*pw(Rho,7)
def run(n):
    c=[COS(i,n) for i in range(n+1)]
    g=C(0)
    for i in range(n):
        t=I(R(i,n).l,R(i+1,n).h)
        w=R(2*i+1,2*n**3)
        for j in range(n):
            ci=I(c[j+1].l,c[j].h)
            g=g+w*(shape(t,ci,True)+shape(t,ci,False))
    g=g*PI.sq()*R(4,7)
    print(n,g.l,g.h, " -> ",g.l/S,g.h/S)
if __name__=="__main__":run(int(sys.argv[1]))

