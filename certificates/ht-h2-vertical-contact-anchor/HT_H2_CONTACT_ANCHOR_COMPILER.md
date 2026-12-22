# Deterministic exact packet for the anchor contact

The standalone compiler uses Python and SymPy. It takes the expanded canonical signed-row TSV, verifies its full SHA-256 and row support, compiles the rational and Euler-master channels, and prints one canonical hashable JSON packet. It has no numerical quadrature or filesystem writes. It was staged but not executed for this handoff.

    python ht-h2-contact-anchor-compiler.py ht-h2-full-T-edge-signed-rows-2026-12-22.tsv

Input SHA-256: 9b59041716ee799325247f7e348585701ac9048d8d49357ddce509d3879bab75. Packet rows are sorted by powers of s and W and give the numerator and positive denominator of each real and imaginary rational coefficient. The channels retain N6, N7, N8 separately and the compiled F polynomial.

## Normalization of the angular coefficient

Use x=rho q, z=rho(1-q), y=t+rho h, with rho=x+z. The absolute real Jacobian is rho² for d rho dq dh. The normal linear width W is V_1 and s=2q-1. At A=1,E=1/2, the exact forms are
```
U_1=(-i/4)(1+i s),
W=-s/2+i(3h/2-1/2).
```
The code expands the literal row factors by rho before changing h to W, preserving the projected rational/master angular channel recurrence and all signed factors. The coefficient of rho² in
```
[N/rho^6] (U/rho)^(-11/2) (V/rho)^(-11/2)
```
is exactly
```
F / (U_1^(15/2) W^(15/2)),
F=N_8 U_1² W²
 -(11/2)N_7(U_2 U_1 W²+V_2 U_1² W)
 +N_6[(143/8)(U_2² W²+V_2² U_1²)+(121/4) U_2 V_2 U_1 W].
```
Thus the projective angular coefficient is this expression times dq dh, with no further volume Jacobian. Spherical radius r and rho satisfy rho=r(omega_x+omega_z), so at lambda=0 the coefficient of d rho/rho agrees with the angular residue density J after coordinate change. This identity applies on the compact projective angular subcharts and to the continued residue by exhausting the U poles using the verified angular order-five estimates. The symmetric regulator gives one half of J for the local pole because the radial exponent is 2 lambda; the common contact formula uses J itself, the quadratic coefficient, not that half residue. The h contour evaluates the pairing of J with log(omega_x+omega_z), for one joint chart. Any later reflection factor for a pair of charts is separate.

For each F entry f s^n W^k, the contour formula uses mu=k-13/2, c(q)=f s^n U_1^(-15/2). It already integrates the h direction in dq dh and does not include dq=ds/2 because the final integral is kept in q. Combine the two exact channels only with the compatible Euler master; no extra common factor from the horizontal-slit compiler is carried over.
