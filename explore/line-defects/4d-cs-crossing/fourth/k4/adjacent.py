"""Check the adjacent Wilson path value and same-ended mixed chamber."""
from fractions import Fraction
from math import comb
import json
import sympy as sp
from swap import (edges, x, y, z, s, v, t, G, Q, Y, Z, FJ, R, divergence,
                  check_faces, transforms)


def field():
    P, length = divergence("adjacent-field.json", FJ)
    px = t**2*v**2*y**2*z
    pv = s*t**2*x**2*(-41*s+8*y)*(x+y)
    pt = s*v**2*x*(43*s*v*(x+z)+(22*s+4*v)*x**2-18*v*x*z)
    for p, b, h in zip(P, edges, [-9*px,0,0,0,-pv/6,-pt/6]):
        assert p.eval(b,0).as_expr() == sp.expand(h)
    transforms()
    # The signed densities on the v and t faces after changing variables.
    u, d, h = sp.symbols("u d h")
    cv = {v:0, y:1-x, t:d/u, s:d/(1-u)}
    ct = {t:0, y:1-v-x, s:v/u-v, z:x*(1-h)/h}
    for num, sub, jac, result in [
        (pv, cv, d/(u*(1-u))**2,
         (x**2*(-41*d+8*(1-x)*(1-u)))**2/((x+d+z-x*x)**6*(x+d+z))),
        (pt, ct, v*x/(u*h)**2,
         h*(v*(1-u)*(43*(1-u)*v+x*(22*h-18*u)))**2 /
         (x*(1-u*v)*(1-u*v-x*h)**6))]:
        a,b,c,r,w=[sp.factor(j.subs(sub, simultaneous=True)) for j in [G,Q,Y,Z,num]]
        assert sp.factor(w**2*jac**2/(a**6*b**2*c*r)-result)==0
    return dict(field=sum(len(p.terms()) for p in P), cleared=length,
                tests=check_faces(P,(FJ,)))


def series():
    k,H,T = sp.symbols("k H T")
    C = (k-R(1,2))*(k+R(1,2))/2
    m,d,p = (H-1/k)/(k-1),H/k,(H+1/(k+1))/(k+1)
    fx = C/(k*(k+1))*(T/(k*(k+1))-(1/k**2-1/(k+1)**2)/2)
    fv = C*(4/(k**2*(k+1)**2)-41/((k+1)**2*(k-1)*k))
    ft = C*(43*(m-2*d+p)/((k-1)*k)+22*(d-p)/(k*(k+1))
            -18*(m-d-1/(k*(k+1)))/k**2)
    B = (43*(H-1)/(48*(k-1)**2)-(65*H+61)/(288*(k-1))
         -(41*H-216*T+796)/(288*k)-(44*H+108*T+121)/(96*k**2)+9/(16*k**3))
    rest = (46*H+72*T+189)/(96*k**2)-(H+3)/(8*k**3)
    nxt = B.subs({k:k+1,H:H+1/(k+1),T:T-1/k**2}, simultaneous=True)
    assert sp.cancel(3*fx+(fv+ft)/18-B+nxt-rest)==0
    pi,l,a,b,c,z3=sp.symbols("pi log2 Li2 Li3 Li4 zeta3")
    endpoint = sp.expand((nxt-rest).subs({k:R(1,2),T:pi**2/2,H:2-2*l}))
    assert endpoint == -3*pi**2/2-R(259,48)-23*l/6
    z2,z4=pi**2/6,pi**4/90
    low = l*l*a+2*l*b+2*c
    # The four pieces after y=1/(1+x) in the final log integral.
    partial = low-2*z4
    integral = -l**4/4+l**4+3*partial-partial-(l**4-z4)/4
    alternating = 7*z4/8-integral/2
    hh = 2*(z2**2-(-z2/2)**2)-8*(z2**2/2-alternating)-4*z2*(-z2/2)
    J = sp.expand(endpoint+(46*7*z3/2+72*5*pi**4/24+189*pi**2/2)/96
                  -(hh+3*7*z3)/8)
    assert J == (367*pi**4/2880-33*pi**2/64-91*z3/96-23*l/6-R(259,48)
                 +l**4/4+low)
    A = 3*(J-5*pi**4/48-7*z3/12+23*pi**2/72+R(15,2))/(32*pi**2)
    return [pi,l,a,b,c,z3],dict(J=J,A=A,central_path=-3*J/(32*pi**2))


def floors(args, values):
    # Exact rational intervals only. Truncate the eta(3) Euler transform,
    # the four convergent half-argument series, and Machin's identity.
    def atan(m):
        acc = sum(Fraction((-1)**i, (2*i+1)*m**(2*i+1)) for i in range(64))
        return acc,acc+Fraction(1,129*m**129)
    p,q = atan(5),atan(239)
    lo = [16*p[0]-4*q[1]]
    hi = [16*p[1]-4*q[0]]
    size = 180
    for k in range(1,5):
        a = sum(Fraction(1,j**k*2**j) for j in range(1,size+1))
        lo.append(a)
        hi.append(a+Fraction(1,2**size))
    z = sum(Fraction(4*(-1)**i*comb(j,i),3*(i+1)**3*2**(j+1))
            for j in range(size) for i in range(j+1))
    lo.append(z)
    hi.append(z+Fraction(4,3*2**size))
    bounds=dict(zip(args,zip(lo,hi)))
    def bound(atom):
        fac, mon = atom.as_coeff_Mul()
        a=b=Fraction(int(fac.p),int(fac.q))
        for var, exponent in mon.as_powers_dict().items():
            if var==1:
                continue
            p,q=bounds[var]
            a,b=min(a*p**int(exponent),a*q**int(exponent)),max(b*p**int(exponent),b*q**int(exponent))
        return a,b
    result={}
    for key,value in values.items():
        L,U=map(sum,zip(*(bound(h) for h in sp.Add.make_args(sp.expand(value)))))
        assert L<U and L*10**42//1 == U*10**42//1
        result[key]=str(L*10**42//1)
    return result


if __name__ == "__main__":
    poly = field()
    args,values = series()
    print(json.dumps(dict(identity=poly, values={k:str(v) for k,v in values.items()},
                          floors_42=floors(args,values)),indent=2))
