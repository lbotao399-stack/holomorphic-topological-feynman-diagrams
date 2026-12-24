#!/usr/bin/env python3
"""Check individual heat-mark weights in two-loop T=1 theta kernels."""
from math import asin, comb, pi, sqrt
from random import Random

def central_rectangle(H, e0, total2, total3, n=256):
    """Independent direct two-dimensional quadrature in square-root ratios."""
    x = sqrt(e0 / total2)
    y = sqrt(e0 / total3)
    result = 0.
    for i in range(n + 1):
        u = x * i / n
        wu = 1 if i in (0, n) else (4 if i % 2 else 2)
        for j in range(n + 1):
            v = y * j / n
            wv = 1 if j in (0, n) else (4 if j % 2 else 2)
            result += (wu * wv * (1-(u/x)**2)**H * (1-(v/y)**2)**H
                       / (1+u*u+v*v)**(H+1.5))
    return (4*H+2) / pi * x * y / (9*n*n) * result

closed = [4*(7*asin(1/sqrt(3))+sqrt(2))/pi-7,
          216-(864*asin(sqrt(6)/4)+28*sqrt(15))/pi]
for H, target in enumerate(closed, 1):
    numerical = central_rectangle(H, 1, H+1, H+1)
    assert abs(numerical-target) < 2e-10
    print(f"Theta 1,{H+1},{H+1}: central share {target:.14f}, "
          f"rectangle error {abs(numerical-target):.3g}, "
          f"outer share {(1-target)/(2*(H+1)):.14f}")

for a, b, c in ((1,1,1),(3,1,1),(1,2,5),(2,7,11)):
    target = 2*asin(a/sqrt((a+b)*(a+c)))/pi
    assert abs(central_rectangle(0,a,b,c)-target)<2e-10
print("worldline mark cross-checks:", 4)

def truncated_power(x, n):
    if x < 0:
        return 0.
    return x**n

def conditional(gamma, eps, k, j):
    l = len(eps[k])
    e = eps[k][j]
    rates = [(sum(eps[i])*gamma[i]/(e*gamma[k]), len(eps[i])-1)
             for i in range(3) if i != k]
    if l == 1:
        p = 1.
        for coef, n in rates:
            p *= truncated_power(1-coef, n)
        return p
    rates.append((sum(eps[k])/e, l-2))
    upper = min(1/r for r, _ in rates)
    poly = [1.]
    for r, n in rates:
        b = [comb(n,i)*(-r*upper)**i for i in range(n+1)]
        q = [0.]*(len(poly)+n)
        for i,v in enumerate(poly):
            for j,w in enumerate(b):
                q[i+j] += v*w
        poly=q
    return (l-1)*upper*sum(v/(i+1) for i,v in enumerate(poly))

def uniform_simplex(l, rng):
    xs = [0., *sorted(rng.random() for _ in range(l-1)), 1.]
    return [v-u for u,v in zip(xs,xs[1:])]

rng = Random(120819)
N = 36000
examples = [(1, ((1,), (1,1), (1,1))), (1, ((1,), (.5,2), (3,1))),
            (2, ((1,), (1,1,1), (1,1,1))), (2, ((2,), (1,1,1), (.5,2,1))),
            (2, ((1,1), (1,1), (1,1,1))), (2, ((.5,3), (1,2), (1,2,3)))]
for H, eps in examples:
    marks = [(k,j) for k in range(3) for j in range(len(eps[k]))]
    counts = [0]*len(marks)
    means = [0.]*len(marks)
    for _ in range(N):
        # Gamma normalization cancels inside each ratio; no coordinate sorting.
        g = [rng.gammavariate(H+1-len(path)+.5,1.) for path in eps]
        vals = [conditional(g,eps,k,j) for k,j in marks]
        assert abs(sum(vals)-1.) < 5e-13
        s = [uniform_simplex(len(path),rng) for path in eps]
        q = [s[k][j]/(g[k]*eps[k][j]) for k,j in marks]
        counts[min(range(len(q)),key=q.__getitem__)]+=1
        for j,p in enumerate(vals):
            means[j]+=p/N
    discrepancy=max(abs(v/N-m) for v,m in zip(counts,means))
    assert discrepancy < .01
    if len(eps[0])==1:
        target=central_rectangle(H,eps[0][0],sum(eps[1]),sum(eps[2]))
        assert abs(target-means[0])<.009
    print("marked-face partition",tuple(map(len,eps)),eps,
          "marks", len(marks), "max Monte Carlo discrepancy",f"{discrepancy:.5f}")
print("positive simplices and all marked faces:", len(examples)*N)

# All-H polynomial construction, independently compared with the
# unreduced rectangle through H=8.  SymPy only supplies rational
# polynomial arithmetic, not integration.
from fractions import Fraction as F
import mpmath as mp
import sympy as sp

def exact_coefficients(H):
    w,a,z = sp.symbols("w a z")
    D = H+1
    f = sp.Poly((1-D*(w-1)+D**2*a*(w-1)**2)**H,w)
    primitive_at_one = sum(f.nth(r)/(2*r-2*H-1) for r in range(2*H+1))
    lower_poly=sp.Poly(primitive_at_one,a)
    lower = sum(F(lower_poly.nth(j))*F(comb(2*j,j),4*16**j) for j in range(H+1))
    c = sp.Rational(D+1,D)
    x2 = c*z
    q2, w2 = 1-x2, c-x2
    upper = sp.Poly(sp.cancel(sum(
        f.nth(r).subs(a,x2*q2)*(w2/q2)**(r-H)/(2*r-2*H-1)
        for r in range(2*H+1))),z)
    assert upper.degree() <= 2*H
    angle = F(0)
    radical = F(0)
    for j in range(2*H+1):
        A = F(upper.nth(j))/4**j
        angle += A*comb(2*j,j)
        for k in range(1,j+1):
            U = F(sp.chebyshevu(k-1,sp.Rational(1,D+1)))
            radical += A*(-1)**k*comb(2*j,j-k)*U/(k*(D+1))
    factor = 2*(4*H+2)
    return -factor*lower, factor*angle, factor*radical

mp.mp.dps = 58
def mpq(f):
    return mp.mpf(f.numerator)/f.denominator

for H in range(1,9):
    D = H+1
    A,B,C = exact_coefficients(H)
    assert C
    phi = mp.asin(mp.sqrt(mp.mpf(D)/(2*(D+1))))
    expected = mpq(A)+(mpq(B)*phi+mpq(C)*mp.sqrt(D*(D+2)))/mp.pi
    error = abs(expected-central_rectangle(H,1,D,D))
    assert error < mp.mpf("5e-9")
    print("exact central face",H,A,B,C,"p =", mp.nstr(expected,12),
          "rectangle error",mp.nstr(error,3))

def general_central(H, B, C):
    w,X,z = sp.symbols("w X z")
    def radial(B,C):
        return sp.Poly(((1-B*(1-X)*(w-1))*(1-C*X*(w-1)))**H, w)
    f = radial(B,C)
    lo=sp.Poly(sum(f.nth(r)/(2*r-2*H-1) for r in range(2*H+1)),X)
    lower = sum(F(lo.nth(j))*F(comb(2*j,j),2*4**j) for j in range(2*H+1))
    def upper(B,C):
        f=radial(B,C)
        c=1+1/B
        q2=1-c*z
        w2=c-c*z
        zer=sp.cancel(sum(f.nth(r).subs(X,c*z)*(w2/q2)**(r-H)/(2*r-2*H-1)
                          for r in range(2*H+1)))
        upper_poly=sp.Poly(zer,z)
        assert upper_poly.degree()<=2*H
        sin2_phi_2=mpq(F(B**2/((B+C)*(B+1))))
        phi=mp.asin(mp.sqrt(sin2_phi_2))
        U=mp.mpf(0)
        for j in range(2*H+1):
            A=mpq(F(upper_poly.nth(j))/4**j)
            U+=A*(comb(2*j,j)*phi
                  + sum((-1)**k*comb(2*j,j-k)*mp.sin(2*k*phi)/k for k in range(1,j+1)))
        return U
    return (4*H+2)*(upper(B,C)+upper(C,B)-mpq(lower)*mp.pi)/mp.pi

for H,B,C in ((1,sp.Rational(5,2),sp.Integer(4)),
              (2,sp.Rational(3,2),sp.Rational(7,4)),
              (3,sp.Rational(1,3),sp.Rational(7,3)),
              (4,sp.Rational(7,2),sp.Rational(2,5))):
    p=general_central(H,B,C)
    error=abs(p-central_rectangle(H,1,float(B),float(C)))
    assert 0<p<1 and error<mp.mpf("5e-9")
    print("asymmetric closed central face",H,B,C,
          "p =",mp.nstr(p,12),"rectangle error",mp.nstr(error,3))
