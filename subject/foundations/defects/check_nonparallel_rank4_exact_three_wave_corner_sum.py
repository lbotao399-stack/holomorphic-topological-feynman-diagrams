from fractions import Fraction as F
import sympy as S
import mpmath as mp

edges={"b":("root","u"),"a1":("root","x"),"d1":("x","u"),
       "a2":("root","y"),"d2":("y","u"),"c":("root","w"),
       "e":("u","w"),"a3":("root","z"),"d3":("z","w")}
def quotient(skip):
    a,b=edges[skip]
    keep="root" if "root" in (a,b) else a
    return {k:tuple(keep if v in (a,b) else v for v in edge)
            for k,edge in edges.items() if k!=skip}
for i in (1,2,3):
    central="b" if i<3 else "c"
    for prefix,remaining in (("a","d"),("d","a")):
        Qedge=quotient(prefix+str(i))
        assert Qedge[remaining+str(i)]==Qedge[central]
assert quotient("b")["c"]==quotient("b")["e"]
assert quotient("e")["b"]==quotient("e")["c"]

w=S.symbols("w",real=True)
u_closed=(S.cos(w)+S.sin(w)/w+w*(S.Si(w)-S.pi/2))/2
u_series=sum((-w*w)**k/(S.factorial(2*k)*(1-4*k*k)) for k in range(6))-S.pi*w/4
assert S.expand(S.series(u_closed-u_series,w,0,11).removeO())==0
mp.mp.dps=35
for q in (mp.mpf("0.02"),mp.mpf("0.5"),mp.mpf("1.9"),mp.mpf("4")):
    quad=mp.quad(lambda s:mp.exp(-2*q*mp.sqrt(s*(1-s)))*mp.cos((1-2*s)*q),[0,.5,1])
    closed=(mp.cos(q)+mp.sin(q)/q+q*(mp.si(q)-mp.pi/2))/2
    assert abs(quad-closed)<mp.mpf("1e-30")
for A,r,s in ((mp.mpf("1.3"),mp.mpf(".4"),mp.mpf(".2")),(mp.mpf(".3"),mp.mpf("2"),mp.mpf(".4"))):
    l=mp.quad(lambda Z:2*A*Z**(-mp.mpf("1.5"))*mp.exp(-4*A*A/Z-r*r*Z*s*(1-s)/4),[0,1,mp.inf])
    assert abs(l/mp.sqrt(mp.pi)-mp.exp(-2*A*r*mp.sqrt(s*(1-s))))<mp.mpf("1e-30")

assert -F(1,9)-F(1,3)==-F(4,9)
assert -2*F(1,3)-F(2,3)==-F(4,3)
assert -F(4,9)-F(4,3)==-F(16,9)
ear0=-4*S.pi**2*S.cos(w)/9-4*S.pi**2*u_closed/3
assert S.series(ear0,w,0,4).removeO().expand()==-16*S.pi**2/9+S.pi**3*w/3
assert S.factor(-(-S.pi**3/3)*(-S.pi/4))==-S.pi**4/12
y=S.symbols("y",positive=True)
assert 4*S.integrate(y/(1+y)**4,(y,0,S.oo))==S.Rational(2,3)
print("All six effective parallel D identifications and both central involutions passed.")
print("Weighted return-bubble Laplace factors, U/Si closed form and exact corner/cusp coefficients passed.")
