# Portable exact coefficient replay and three k=2 Prony fixtures

This standard-library-only Python script independently replays the leading Watson coefficients from the archived closed integrals
  N_−(p)=∫ z^(1/2)(1−z)^3(1−pz)^4(1+6pz²+p²z⁴)/(1−pz²)^7 dz,
  H_−(p)=∫ 4z^(3/2)(1−z)^4(1−pz)^3(1+pz²)/(1−pz²)^7 dz.
All integration is a finite generalized binomial/Beta coefficient extraction; all arithmetic is exact rational. The synthetic input coefficients are generated from fixed deterministic (x,w) with ordinary narrow Gaussian Watson rules, then fed to the ratio-only reconstruction. It is not a simulation of noisy raw amplitudes or a substitute for the analytic remainder theorem. No project code imports.

```python
from fractions import Fraction as F
from math import comb, isqrt

def rise(a, n):
    out = F(1)
    for j in range(n):
        out *= a+j
    return out

def beta_ratio(a, b, m):
    return rise(a,m)/rise(a+b,m)

def integral_coeff(n, J, poly, a, b):
    acc = F(0)
    for j in range(J+1):
        for k, ck in enumerate(poly):
            ell = n-j-k
            if ell >= 0:
                acc += (-1)**j * comb(J,j)*ck*comb(ell+6,6) * \
                       beta_ratio(a,b,j+2*k+2*ell)
    return acc

# All spatial coefficients are divided by N_-(0)=B(3/2,4).
# 4 B(5/2,5) / B(3/2,4) = 96/143.
A = [integral_coeff(j,4,[1,6,1],F(3,2),F(4))*rise(F(1,2),j)
     for j in range(4)]
D = [F(96,143)*integral_coeff(j,3,[1,1],F(5,2),F(5))*rise(F(1,2),j+1)
     for j in range(3)]
assert A == [F(1), F(3,22), F(-555,9724), F(-20685,369512)]
assert D == [F(48,143), F(120,2431), F(2520,46189)]

def frac_sqrt(v):
    a, b = isqrt(v.numerator), isqrt(v.denominator)
    assert a*a == v.numerator and b*b == v.denominator
    return F(a,b)

def roots_desc(s, p):
    d = frac_sqrt(s*s-4*p)
    return (s+d)/2, (s-d)/2

def masses_from_u(u, omega):
    x = tuple(1/frac_sqrt(z) for z in u)
    w = tuple(v*t for v,t in zip(omega,x))
    denom = sum(abs(z) for z in w)
    sign = 1 if w[0] > 0 else -1
    return x, tuple(sign*z/denom for z in w)

def ratio_coeff(x, w, shift=0):
    U = [sum(t*y**(-2*j-1) for y,t in zip(x,w)) for j in range(4)]
    # shift=0 computes coefficients of Q/s; shift=1 computes Q itself.
    q = []
    for j in range(3):
        rem = D[j]*U[j+1]
        for i in range(1,j+1):
            rem -= A[i+shift]*U[i+shift]*q[j-i]
        q.append(rem/(A[shift]*U[shift]))
    return q

def moments_from_b(b):
    m = [F(1)]
    for j, _ in enumerate(b):
        m.append(sum(A[i]*m[i]*b[j-i] for i in range(j+1))/D[j])
    return m

x = (F(1),F(2))

# Generic signed: use b0,b1,b2 of Q/s.
w = (F(3,4),F(-1,4))
b = ratio_coeff(x,w)
assert b == [F(276,715), F(-1281,668525), F(13334129541,145310594000)]
_, m1,m2,m3 = moments_from_b(b)
den = m2-m1*m1
S,P = (m3-m1*m2)/den, (m1*m3-m2*m2)/den
u = roots_desc(S,P)
omega1 = (m1-u[1])/(u[0]-u[1])
assert masses_from_u(u,(omega1,1-omega1)) == (x,w)

# Balanced M0=0: use only b0,b1 of Q/s.
w = (F(1,2),F(-1,2))
b = ratio_coeff(x,w)[:2]
assert b == [F(84,143), F(-1191,26741)]
_, m1,m2 = moments_from_b(b)
p = (-m1+frac_sqrt(5*m1*m1-4*m2))/2
S = frac_sqrt(m1+p)
amin, amax = roots_desc(S,p)  # descending reciprocal locations
assert (1/amin,1/amax) == x

# U0=0: use q0 fixed, q1,q2 of Q.
w = (F(1,3),F(-2,3))
q0,q1,q2 = ratio_coeff(x,w,shift=1)
assert [q0,q1,q2] == [F(32,13), F(5000,2873), F(66638375,24127454)]
r2 = A[1]*q1/(D[1]-q0*A[2])
r3 = (A[1]*q2 + A[2]*r2*q1)/(D[2]-q0*A[3])
assert masses_from_u(roots_desc(r2,r2*r2-r3),(F(1),F(-1))) == (x,w)
```
The numerical-looking fractions above were independently checked with BigInt coefficient arithmetic. The reconstruction formulas use no access to the synthetic U moments beyond their role in producing the test ratio input.
