from fractions import Fraction as F
from math import isqrt

G=10**36
def root(a):
    k=isqrt(a.numerator*G*G//a.denominator)
    return F(k,G), F(k+1,G)

piL=F("3.141592653589793")
piU=F("3.141592653589794")
Flo=8*piL*root(piL)[0]
Fhi=8*piU*root(piU)[1]
Blo=F(".013467778404685252")
Bhi=F(".013580906495024018")

def error(H,K):
    h=F(1,2**H)
    eta=F(1,2**K)
    assert h<=eta/4 and eta<=F(1,4)
    v=h*h*root(h)[1]
    etal=root(eta)[0]
    logU=K*F(".694")
    return (200*h*eta**2*(logU+F(1,2)) +
            200*h**3/eta**2 + 10_000*h**4/eta**4 +
            2000*v/eta + 10*h**4/eta**3)
p=10**24
for H in (16,20,24,30):
    K=min(range(2,H-1), key=lambda k:error(H,k))
    h=F(1,2**H)
    e=error(H,K)
    lo=max(0,Flo*Blo*h-e)
    up=Fhi*Bhi*h+e
    ed=-(-e.numerator*p//e.denominator)
    ld=lo.numerator*p//lo.denominator
    ud=-(-up.numerator*p//up.denominator)
    print(H,K,ed,ld,ud)
print("All error and endpoints scaled by",p)
