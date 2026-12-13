"""Evaluate the x and v faces by integrating the two parallel pairs separately."""
from functools import cache
import json
from math import comb
from pathlib import Path
import sympy as S


x,y,z,s,v,t = S.symbols('x y z s v t')
a,b,U,V = S.symbols('a b U V',positive=True)
r = S.symbols('r',positive=True)
A,B,P = S.symbols('A B P')


def zero(w):
    assert S.cancel(w)==0


def geometry():
    Q,W = x+y+v,s+t+v
    G = S.Matrix([[Q,-v,-x],[-v,W,-t],[-x,-t,t+x+z]]).det()
    Y,T = G.diff(y),G.diff(t)
    for f in [Q,G,Y,T]:
        zero(f-f.xreplace({x:v,v:x,s:z,z:s}))
    alpha,beta = S.symbols('alpha beta')
    change = {x:0,y:a/alpha,v:a/(1-alpha),t:b/beta,z:b/(1-beta)}
    L,M = a/(alpha*(1-alpha)),b/(beta*(1-beta))
    zero(Q.subs(change)-L)
    zero(G.subs(change)-L*M*(s+a+b))
    zero(Y.subs(change)-M*(s+change[v]+b))
    zero(T.subs(change)-L*(s+change[z]+a))
    for j,d,l in [(alpha,a,L),(beta,b,M)]:
        J = S.Matrix([d/j,d/(1-j)]).jacobian([d,j])
        zero(J.det()**2-(l*l/d)**2)
    fx = t**2*v**2*(90*s*v*y+249*s*v*z+90*s*y**2+90*v*y**2-371*v*y*z-72*v*z**2)/10
    fv = -3*s*t**2*x**2*(2*s*x+89*x*z+15*y**2)/10
    field = json.loads(Path(__file__).with_name('identity-field.json').read_text())
    assert field['variables']==['x','y','z','s','v','t']
    for i,expected in [(0,fx),(4,fv)]:
        face=0
        for key,coefficient in field['terms'][i].items():
            powers=list(map(int,key.split()))
            if powers[i]==0:
                face+=S.Rational(coefficient,field['scale'])*S.prod(
                    e**j for e,j in zip((x,y,z,s,v,t),powers))
        zero(face-expected)
    result = fx+fv.xreplace({x:v,v:x,s:z,z:s})
    return S.Poly(result,v,y,z,t,s)


@cache
def H(n,r,angle):
    if n==0:
        return angle
    return ((2*n-1)*(1+r**2)*H(n-1,r,angle)-r)/(2*n)


def first(i,j):
    return 4*sum((-1)**d*comb(3-i,d)*H(3-j+d,1/r,A)
                 for d in range(4-i))/(1+r**2)**(i+j-2)


def second(n,k):
    return 4*r**(2*(n+k))*sum((-1)**d*comb(2-n,d)*H(d,r,B)
                               for d in range(3-n))/(1+r**2)**(n+k+1)


@cache
def integrated(n,k):
    R = 1+r*r
    primitive = {
        (0,0):(-4*B**2+B*r**3-5*B*r-r**2)/2,
        (0,1):(-6*B**2*R+B*r**5-7*B*r**3-12*B*r-r**4-r**2+5)/(2*R),
        (1,0):-2*(B**2*R+B*r**3+2*B*r-1)/R,
        (1,1):-(9*B**2*R**2+8*B*r**5+30*B*r**3+18*B*r-15*r**2-12)/(4*R**2),
        (2,0):-(3*B**2*R**2+10*B*r**3+6*B*r-5*r**2-4)/(4*R**2),
    }[n,k]
    zero(primitive.diff(r)-primitive.diff(B)/R-second(n,k))
    return primitive.subs(B,P-A)-primitive.subs({r:0,B:P})


def outer(poly):
    value=0
    for (i,j,n,m,d),coef in poly.terms():
        assert m==2 and d in (0,1)
        inner = integrated(n,0)
        if d:
            inner = r*r/(1+r**2)*inner-integrated(n,1)
        value+=coef*first(i,j)*inner
    return S.cancel(value)


def reduce(value):
    den = 1+r**2
    terms = [
        -(984*P*r**6+118*P*r**4-1448*P*r**2-18*P-754*r**5-1531*r**3-9*r)/(20*r**3*den**2),
        -(320*P*r**6+3192*P*r**4+2908*P*r**2+36*P-1178*r**7+403*r**5+2172*r**3+27*r)/(20*r**4*den**2),
        (1710*P*r**6+3134*P*r**4+1442*P*r**2+18*P+599*r**5+2154*r**3+27*r)/(20*r**5*den),
        -(855*r**4+712*r**2+9)/(20*r**5)]
    primitive = sum(f*A**j for j,f in enumerate(terms))
    remainder = (-36*A**3+72*P*A**2+S.Rational(332,5)*A-S.Rational(246,5)*P
                 +14*A*(A-P)/r)/den
    zero(value-primitive.diff(r)-primitive.diff(A)/den-remainder)
    ends=[]
    for change in ({A:S.atan(r)},{r:1/r,A:P-S.atan(r)}):
        p = primitive.subs(change,simultaneous=True)
        ends.append(S.expand(p.series(r,0,1).removeO()))
    assert ends==[S.Rational(81,2),0]
    poly = S.expand(den*remainder-14*A*(A-P)/r)
    result = ends[1]-ends[0]+S.integrate(poly,(A,0,P))-14*7*S.zeta(3)/8
    return ends,result


def main():
    poly = geometry()
    ends,result = reduce(outer(poly))
    expected = 15*S.pi**4/16-4*S.pi**2-49*S.zeta(3)/4-S.Rational(81,2)
    zero(result.subs(P,S.pi/2)-expected)
    print(json.dumps(dict(combined=str(poly.as_expr()),moments=integrated.cache_info().currsize,
                          endpoints=list(map(str,ends)),integral=str(expected)),indent=2))


if __name__=='__main__':
    main()
