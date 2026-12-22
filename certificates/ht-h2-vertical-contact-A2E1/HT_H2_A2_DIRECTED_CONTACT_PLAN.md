# Directed one-dimensional enclosure plan for the A=2, E=1 contact

Use the actual exact Hermite/de Rham packet with SHA-256 176e80e0d30c1151ffd9160f35d85954dd8efd2b2e9792fc435f49a952364619. It supplies P, Q_e, the rational and Euler-master numerator H, and their certified decompositions for both sides. This note designs a directed enclosure; no checker or quadrature is executed here.

## Recover the normalization and sheet without an extra square-root sign

Write gamma=y0 b/4=(-6-3i)/60, so U_1=gamma P(t)/t and W_res=Q_e(t)/(2t). Define
```
y_tilde=t sqrt(U_1) sqrt(W_res),        y_tilde²=(gamma/2) P Q_e.
```
Both roots in this formula are the continued lower-half roots at the evaluated longitudinal poles. In fact, on 0<=q<=1,
```
U_1=y0 b[(1-q)+2i q],  Im U_1=-(1+3q)/5<0.
W_res=-(4/5)s+e 3 sqrt((1+s²)/2) + i[-1+(3/5)s],
s=2q-1.
```
For e=+ with s<=0 and e=- with s>=0, Re W_res has sign e and modulus at least 3/sqrt(2); its imaginary part lies in [-8/5,-2/5]. The principal square roots therefore agree with the specified vertical branches at the residue points. The definition of y_tilde avoids separately choosing a phase of sqrt(gamma/2).

Each normalized channel differential in the packet is H dt/(Z y), with Z=P^7 Q_e^6 and y²=P Q_e. With the y_tilde lift its contribution including the contour and projective factor is
```
[-e pi gamma^(-7)/(2C)]  integral H dt/(Z y_tilde),   C=3.
```
The factor 1/2 is from dq=ds/2, since H included ds rather than dq. The existing de Rham identity writes the y_tilde primitive and remainder exactly as
```
 d[ y_tilde X / ((gamma/2) Z) ]
 + [c0+c2(t²+alpha t)] dt/y_tilde,
 alpha=D_3/(2 D_4), D=P Q_e.
```
The factor gamma/2 in the primitive is necessary because y_tilde²=(gamma/2)D. The marked sides stay separate, on increasing real t intervals [sqrt(2)-1,1] for e=+ and [1,sqrt(2)+1] for e=-. No endpoint reversal or reflection factor is inserted. This is one edge.

## Directed strategy and explicit error

1. Pin the packet digest. Parse its algebraic coefficients in Q(i,sqrt(2)) into outward dyadic rectangles. Start at 192 or 256 bits to reduce the endpoint polynomial cancellation already seen at the anchor; use exact Horner for X and polynomial evaluation for P,Q_e. Evaluate the algebraic primitive at each positive real endpoint with the indicated y_tilde lift.
2. Parameterize each t interval by t=a+(b-a)z, 0<=z<=1. On each z cell enclose the entire integrand rectangle [c0+c2(t²+alpha t)](b-a)/y_tilde. Every interval square root and reciprocal must prove denominator separation; the branch inequalities above hold pointwise and make this possible on sufficiently fine cells. The Minkowski sum of each rectangle times its cell length is the certified integral enclosure, with both rounding and quadrature error included. Half its final width bounds error relative to the center componentwise. Do not infer a sign if either desired component still straddles zero.
3. Bound the master independently, with T=-i and sqrt(T)=(1-i)/sqrt(2):
```
M=sqrt(T) Log[ (1+i)/sqrt(2) + sqrt(1+i) ].
```
The argument of the logarithm lies in quadrant I and the square root of 1+i is principal, agreeing with the integral germ. Use directed atan via half-angle reductions and alternating series, and log modulus via the odd-power atanh series with the exact geometric tail. This avoids an additional quadrature. Multiply rational/master enclosures only after summing the two oriented sides in their correct branches.
4. Optionally verify against the original one-dimensional integrand H/(Z y_tilde), using exactly the same factor and branches, or recompile the original Gaussian-rational F polynomials and avoid expanded H. Reduced-path endpoint terms can partly cancel its period remainder, so a broad reduced enclosure is inconclusive, not evidence for zero. A tighter directed Taylor-cell method or a different representation must retain the original box as provenance.

The procedure encloses a definite value only for the specified local vertical contact on these two side curves. It makes no inference about generic nearby definite values, period transcendence, or a physical Gaussian contour.
