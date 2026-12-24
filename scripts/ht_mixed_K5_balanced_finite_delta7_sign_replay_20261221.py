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
def bound(t,c,large_y):
    T=1+t
    d=((1-t).sq()+2*t*(1-c)).sqrt()
    E=T+d
    x=(1-(2*d/E).clip(0,S)).sqrt()
    x2=x.sq(); x4=x2.sq()
    p=5*x4+2*x*x2+2*x2+2*x+5
    q=5*x4-2*x2+5
    v=x/(2+x)
    v2=v.sq()
    ll=2*(v+v*v2/3)
    lu=ll+2*v*v2.sq()/(5*(1-v2))
    K=(4*(1+x2)*q*(C(694)/1000)-16*x*(1+x4)*ll+x2*(1-x)/(1+x)*p-(x4*x2+15*x4+51*x2+53))/768
    F=(1+x2)*(C(693)/1000)-(3+x2)/4-x*lu
    y,u=(C(1),t) if large_y else (t,C(1))
    w=(835*y.sq()-29*u.sq()-798*t*c)/2352
    w=I(max(0,w.l),max(0,w.h))
    # Drop two independently negative terms. Remaining is an upper by V<=0.
    return E*E.sq()*K + w*(-E*F + T*(C(5)/8))
# All constants not in the kernel also verified analytically.
lo=2*sum((Q(1,(2*k+1)*3**(2*k+1)) for k in range(6)),Q())
hi=lo+Q(2,13*3**13)*Q(9,8)
assert Q(693,1000)<lo<hi<Q(694,1000)
assert 2*hi-Q(1,7)<Q(5,4) and Q(14,27)>Q(1,7)
for large_y in [True,False]:
    stack=[(I(0,S),I(-S,S),0)]
    leaves=0; maxh=-10**100; maxdepth=0
    while stack:
        t,c,depth=stack.pop()
        val=bound(t,c,large_y)
        if val.h<=-S//50:
            leaves+=1; maxh=max(maxh,val.h); maxdepth=max(maxdepth,depth)
            continue
        assert depth<24,(t.l,t.h,c.l,c.h,val.h)
        if 2*(t.h-t.l)>=c.h-c.l:
            m=(t.h+t.l)//2
            stack.extend([(I(t.l,m),c,depth+1),(I(m,t.h),c,depth+1)])
        else:
            m=(c.h+c.l)//2
            stack.extend([(t,I(c.l,m),depth+1),(t,I(m,c.h),depth+1)])
    print("larger y:",large_y,"leaves:",leaves,"depth:",maxdepth,
          "max upper x 10^12:",maxh)

