# The next radical in the paired \(T=1\) simplex fibre

This is a companion to [the paired-star form and fibre reduction](paired_star_forms.md),
with the same chart and base. It locates a simultaneous rationalization
obstruction for the **unit rational numerator** of its two-variable
square-root geometry. The graph numerator is generally not one.
We do not identify the minimal period class of the actual graph.

Use the fixed retained times \(A=T_{uA}, B=T_{uB}, C=T_{AB}\) and
interior fractions \(r_1,r_2\), and write
\[
 \begin{gathered}
 b_1=C r_1r_2,\quad d_1=A r_2+B r_1,\quad
 b_2=C(1-r_1)(1-r_2),\quad d_2=A(1-r_2)+B(1-r_1),\\
 \mathcal D=b_1d_2+d_1(b_2+d_2).
 \end{gathered}
\]
The chart's unit-numerator integral over \(a,b\ge0\) with
\(a+b\le1\) is
\[
 \begin{aligned}
 I={}&-\frac{4\sqrt{b_2}}{d_2\sqrt{d_1}}
             \arctan\sqrt{\frac{d_1}{b_1}}
       +\frac{4\sqrt{\mathcal D}}{d_1d_2}
             \arctan\sqrt{\frac{\mathcal D}{b_1b_2}}\\
    &-\frac{4\sqrt{b_1}}{d_1\sqrt{d_2}}
             \arctan\sqrt{\frac{d_2}{b_2}} .
 \tag{1}
 \end{aligned}
\]
For the first integration use the conic substitution in
[the paired proof](paired_star_forms.md#two-simplex-fractions-at-fixed-retained-data):
it gives \(2\arctan\sqrt{d_1(1-b)/b_1}/\sqrt{d_1}\), divided
by \(\sqrt{b_2+d_2b}\) for the second integration.
Put \(K=b_2+d_2\), \(k=\sqrt{d_1/(b_1d_2)}\) and
\(y=\sqrt{b_2+d_2b}\). The remaining integral is
\[
  \frac4{d_2\sqrt{d_1}}\int_{\sqrt{b_2}}^{\sqrt K}
       \arctan(k\sqrt{K-y^2})\,dy .
\]
Integration by parts reduces this expression to
\(kK\int \sin^2\theta/(1+k^2K\cos^2\theta)\,d\theta\) with
\(y=\sqrt K\sin\theta\), and yields (1). The arctangents in (1)
are their real positive branches.

## Where the conic route stops

Keep \(A,B,C>0\) and \(r_2\in(0,1)\) fixed and regard \(r=r_1\)
as the next integration variable. The first term of (1) can be
rationalized in all its square roots simultaneously. Put
\(\rho=\sqrt{(1-r)/r}\), \(U=\sqrt{d_1/r}\);
then \(U^2=A r_2(1+\rho^2)+B\) is a conic with the point
\((\rho,U)=(0,\sqrt{A r_2+B})\). Both the arctangent argument
and its coefficient are rational in this pair over the fixed
algebraic prefactors (the coefficient contains \(\rho/U\)).
The last term is the reflected case. A single-environment rational
integration of either term can therefore use the elementary/dilog
route, without a new radical curve.

The middle term requires both \(\sqrt{\mathcal D(r)}\) and
\(\sqrt{r(1-r)}\) in any simultaneous rationalization of its
coefficient and argument. An explicit identity is
\[
 \mathcal D
 = A(A+C)\,r_2(1-r_2)+B(B+C)\,r(1-r)
       +AB\,[r_2(1-r)+r(1-r_2)] .
\]
This is a quadratic in \(r\) with leading coefficient \(-B(B+C)\)
and is strictly positive at both \(0\) and \(1\).
It has one root below zero and one above one, by its negative
leading term and continuity; these are its two distinct roots.
Consequently
\[
 Y^2=r(1-r)\mathcal D(r)
\]
is a nonsingular genus-one curve: the separable quartic has four
distinct branch points on the projective line.
A simultaneous rational change of variables for both radicals
would give a nonconstant rational parametrization of this curve,
which is impossible. This obstructs a specific conic-based
continuation at the next fraction, **not** a different analytic
reduction, a cancellation with other numerator terms, or an
elementary or polylogarithmic representation of the summed
physical integral. It is a genus statement about the intermediate
radical geometry only.

Run `python subject/foundations/bv/marked/verify_paired_star_next.py`.
The control checks the discriminant identity symbolically and
compares (1) to the pre-evaluated angular antiderivative at several
interior rational tuples. The predecessor's replay independently
compares that antiderivative against the original two-dimensional
simplex integral.
