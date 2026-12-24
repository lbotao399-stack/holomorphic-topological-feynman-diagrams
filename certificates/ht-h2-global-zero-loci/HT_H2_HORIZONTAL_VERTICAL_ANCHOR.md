# Exact comparison of horizontal and vertical H2 slit residues

For the symmetric |UV| regulator and reflection-matched transported charts, the constant-test signed total residue is the single-edge angular coefficient. The factor 1/2 from the local r^(2lambda-3) radial residue is canceled by the two equal reflected contributions. No other stratum has a pole at lambda=0 under the scoped global symmetric prescription. This comparison changes the prescribed slit, not the underlying star quadratics.

In the projective chart use rho=x+z, q=x/rho, h=(y-t)/rho, s=2q-1 and W=V_1. The first normalized star is independent of h. The second is W=X(q)+iC(h+h_0(q)), with C=A+E and X=A²(1-2q)/(1+A²). The exact angular residue jet, after taking common denominator U_1^(15/2)W^(15/2), has numerator
```
F=N_8 U_1² W²
 -(11/2) N_7 (U_2 U_1 W²+V_2 U_1² W)
 +N_6 [(143/8)(U_2² W²+V_2² U_1²)+(121/4) U_2 V_2 U_1 W].
```
Its polynomial degree in (s,W) is at most 12: each N_m has degree at most m after affine substitution of the projective coordinates, and U_1,W and U_2,V_2 have degrees at most one and two respectively. The full row support i+k+p>=5 also bounds h degree of N_m by m-5. Consequently all h primitives for the residue terms decay at both ends.

For the vertically transported slit the h derivative is tangent to the slit. The homogeneous continued half-integer powers obey the ordinary primitive identity even at the singular normal origin, since any point-supported ambiguity has integer degree. Integrating each decaying primitive gives zero. Thus the matched vertical-slit total residue vanishes.

For the horizontal principal slit at the level of W, a line with X<0 crosses the negative real cut. For W^gamma the lower and upper limits of W^(gamma+1)/[iC(gamma+1)] give the jump
```
-2 sin(pi mu) (-X)^mu / (C mu),    mu=gamma+1.
```
The pushforward across X=0 is the homogeneous continuation of that negative-axis power, uniquely since mu is not an integer. No sign arises from a real volume Jacobian on the reflected half.

At the anchor A=1,E=1/2, U_1=(-i/4)(1+i s) and -X=s/2 on the crossing side 0<s<=1. For a monomial s^n W^k in F, the exact change w=s/(1+i s) turns the remaining normal finite-part integral into the binomial integral of w^(n+k-13/2)(1-iw)^(12-n-k). The lower endpoint contributes zero constant term termwise, since antiderivative exponents are nonzero half-integers. Use the continuous w branch with arg w between -pi/4 and zero. With w_0=(1-i)/2, the common nonzero algebraic factor removed by the replay is
```
(-i/4)^(-15/2) (1/2)^(-13/2) w_0^(-11/2),
```
where the first branch follows the chosen nonvanishing U factor and the endpoint power follows the path just specified. The jump sine, 1/C, the 1/2 from dq=ds/2, and k-dependent powers of 1/2 are included in the exact coefficients, not in an extra normalization.

The remaining coefficient is P+Q M with
```
P=(-4003672021+2104411913 i)/17139949476249600,
Q=60062521/173130802790400-(107968249/5713316492083200)i.
```
The compatible Euler master M is the germ integral of (1+u²/T)^(-1/2) from zero to one, T=-i/2, equal to sqrt(T) asinh(1/sqrt(T)) with matching branches. The exponential of the asinh is a nonzero algebraic solution of w-w^(-1)=2/sqrt(T), and is not one. Hermite–Lindemann therefore implies the asinh and M are transcendental. Since Q is nonzero and P,Q are algebraic, the horizontal-slit total residue is nonzero. This is a comparison at the explicit anchor, not a claim for all parameters, a contour equivalence, or proof that the fresh physical split-cube branch is prescribed by either slit.

Replay (put the expanded canonical signed-row TSV next to the script, or pass its path):
```sh
python ht-h2-horizontal-anchor-residue-replay.py ht-h2-full-T-edge-signed-rows-2026-12-22.tsv
```
The script is standalone apart from Python/SymPy and the pinned full row input.

For the pinned row input, decompress the plain TSV from `full_T_signed_rows.tsv.gz` in the sibling full numerator certificate. Fresh independent execution of the standalone wrapper matched both exact Gaussian-rational coefficients and the nonzero master guard.
