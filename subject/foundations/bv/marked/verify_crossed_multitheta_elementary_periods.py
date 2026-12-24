import sympy as q
import mpmath as m
x=q.symbols("x",positive=True)
s=q.sin(x);c=q.cos(x); b=q.pi/2
B=x-s*c
W0=q.pi-2*x
W=W0-2*s*c
WG=W0/2-s*c*(1+2*c*c)
J1=(q.Rational(1,2)+s*s)*W0-3*s*c
H=-q.cot(x)/4+q.Rational(3,8)*B/s**4
H2=q.Rational(15,16)*B/s**4-q.Rational(3,4)*x/s**2+q.cot(x)/8
F=1/s**2-q.Rational(3,2)*c*B/s**5
F2=1/s**2-q.Rational(15,4)*c*B/s**5+q.Rational(3,2)*c*x/s**3
for u,v in ((q.diff(H,x),F),(q.diff(H2,x),F2),(q.diff(WG,x),4*c*c-8*c**4),(q.diff(J1,x),2*s*c*W0-4*c*c)):
    assert q.trigsimp(u-v)==0
assert q.limit(B*q.cot(x)**3,x,0)==q.Rational(2,3)
lim=q.limit(-q.Rational(15,16)*J1*B/s**4+q.Rational(5,16)*W0*q.cot(x),x,0)
assert lim==q.Rational(15,8)
m.mp.dps=90
eps=m.mpf("1e-19")
def funcs(t):
    s=m.sin(t);c=m.cos(t)
    B=t-s*c;W0=m.pi-2*t
    W=W0-2*s*c
    WG=W0/2-s*c*(1+2*c*c)
    J1=(m.mpf(".5")+s*s)*W0-3*s*c
    F=1/s**2-m.mpf(3)/2*c*B/s**5
    F2=1/s**2-m.mpf(15)/4*c*B/s**5+m.mpf(3)/2*c*t/s**3
    FW=J1*(m.mpf(5)/2/s**2-1)+3*c*B/(4*s**5)*(s*s*W-5*J1)
    return (W*F,W*F2,WG*F,FW)
targets=(m.mpf(1)/3,3*m.pi**2/8-m.mpf(11)/3,3*m.pi**2/8-m.mpf(11)/3,m.mpf(7)/3-3*m.pi**2/16)
for j,target in enumerate(targets):
    val=m.quad(lambda t:funcs(t)[j],[eps,m.mpf(".1"),m.mpf(".7"),m.pi/2])
    assert abs(val-target)<m.mpf("1e-17")
    print(j,m.nstr(val,28),m.nstr(abs(val-target),8))
print("source coefficients cA,cB,cC:",m.nstr(2*m.pi**2/105-m.mpf(62)/315,28),m.nstr(2*m.pi**2/105-m.mpf(4)/15,28),"2/21")
