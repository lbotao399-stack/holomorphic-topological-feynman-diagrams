# Positive rational root-exponential half edge in the full physical measure

> **Physical edge assignment clarification.** The pinned physical implementation uses the half edge on `y–u`, not `x–u`, with ordinary edges `x–y` and `x–u`. The pointwise rational envelope is independent of these labels. See [the correction and scope](PHYSICAL_EDGE_ASSIGNMENT_ERRATUM.md) before using any physical integral constants.


Canonical fixed real mixed K5 at Schwinger label 2244343341, actual
moving physical mode zero I. This contrasts the established degree
D^-2 minimax for positive polynomial resolvent lowers with a
positive rational construction. Both ordinary projected kernels
can be kept exact as V(1); the only approximation here is the half
power. The full physical inclusion of both rational surrogates is
proved, including all ideal rims. Their remaining planar integrals
are not numerically evaluated, so the fixed-period bracket does
not change. This is not a low-rank separable tensor claim.

## Exact directed positive rational Stieltjes approximation

Write X=1-S in (0,1]. The exact unprojected half resolvent is
\[
 X^{-1/2}=\frac2\pi\int_0^\infty\frac{dt}{X+t^2}
 =\frac{1}{\pi\sqrt X}\int_{\mathbb R}
       \operatorname{sech}(s-\tfrac12\log X)\,ds .
\]
Set q>1, h=log q, nonnegative integer left and right truncation
ranks M_-, M_+, and
\[
 T(X)=\frac{2h}{\pi}\sum_{k=-M_-}^{M_+}\frac{q^k}{X+q^{2k}}.
\]
Its infinite rule relative error is uniformly bounded in X by
\[
 \delta=\frac{4 e^{-\pi^2/h}}{1-e^{-\pi^2/h}}.
\]
Indeed the Fourier transform with exp(-i omega s) convention
of sech(s) is pi/cosh(pi omega/2). To derive it use y=e^s and
then u=y²: the transform is the beta integral of
u^((1-i omega)/2-1)/(1+u), with value pi/cosh(pi omega/2).
The periodized sech function has Fourier coefficients obtained
by absolutely convergent integral and sum; the Fourier series
is absolutely convergent. Evaluating it at the shifted lattice
point explicitly yields the relative image sum, with absolute
nonzero modes no greater than 2 sum_{j>=1} sech(j pi²/h).
The elementary sech bound proves the displayed delta uniformly;
no asymptotic quadrature assertion is needed.

The omitted negative k tail of the infinite rule is <=c_-/X
and the positive k tail <=c_+, where
  c_-=(2h/pi)q^(-M_-)/(q-1),
  c_+=(2h/pi)q^(-M_+)/(q-1).
These follow respectively by dropping the user denominator's
q^{2k} or X, then summing the positive geometric tails.
For any directed delta_bar>=delta with delta_bar<1, define
\[
 L=T/(1+\bar\delta),\qquad
 U=(T+c_-/X+c_+)/(1-\bar\delta).
\]
They are nonnegative and L<=X^-1/2<=U pointwise. Their pointwise
width is at most
\[
 [2\bar\delta X^{-1/2}+c_-/X+c_+]/(1-\bar\delta).
\]
For the width bound use T<=(1+delta_bar)X^-1/2.
All scalings are positive; with rational q the shifts and their
unscaled residues are exact rational. Transcendental common h/pi
may be enclosed outward, for example by bounded positive atanh
series and an independent Machin pi enclosure. If exact rational
coefficients are desired, take directed lower constants in L and
upper constants in U; any chosen arithmetic enclosure loss is
separate from the exact analytic width formula above.

Each normalized pair half term is .5 times the S^3 angular mean.
A shifted term maps after averaging to the established elementary
V(lambda) for lambda=(1+q^(2k))^-1, since
  q^k/(X+q^(2k))=q^k lambda/(1-lambda S).
Thus the lower is a positive finite sum of shifted V; the upper
adds positive exact V(1) and constant 1/2 supplements. Both other
ordinary edges are already elementary V(1). Pair orientations
are averaged separately; positivity guarantees ordering of the
three-factor physical trace.

## Finite physical integrability of upper supplements

Let I_FFF denote the same normalized physical mode-zero integral
but with G replaced by F on the half edge xu, all other factors
unchanged. On a projected pair write
X=a+b t², a=1-A-B, b=R_x R_u>0, and
t=sin(theta/2), whose S^3 probability density is
(16/pi)t² sqrt(1-t²). The ratio F/G is the expectation of X^-1/2
under the density tilted by X^-1/2. Lowering a to zero increases
the integrand and shifts the normalized t law toward smaller t:
the ratio of weights at larger to smaller a is nondecreasing
in t, so use the two-copy covariance inequality. At a=0,
F=2/b and G=8/(3 pi sqrt(b)); hence globally on the open disk
  F/G <= 3 pi/(4 sqrt(R_x R_u)).
Use the already verified physical balanced marginal
  dI <= D0 k(x) dx dr after discarding the other site angle/radius,
  D0<196, k(x)=x(.5+log(1/x)), x=R_x,r=R_u.
This is the actual mode-zero normalized mass marginal, not a
point count. Its inverse-square-root product moment is
int_0^1 k(x)/sqrt(x) dx * int_0^1 r^-1/2 dr = (7/9)*2.
Therefore I_FFF <= 196 (3pi/4)(14/9) <720.
In particular the exact full ordinary supplement is integrable.
The constant supplement (half of a constant pair kernel) is
no greater than exact G pointwise since X<=1. Using the already
certified I<1.5 (earlier direct mode-zero component upper suffices),
the full *normalized physical* bracket between the two rational
surrogate integrals has width no greater than
\[
 \frac{ 3\bar\delta
             +720 c_- + (3/2)c_+}{1-\bar\delta}.
\]
This derivation controls the ideal anchor and other small-chord
probability mass without discarding a physical rim.

## Explicit root-exponential cost and practical finite fixture

For a symmetric family with M_-=M_+=s² and rational
q=1+3/s, one has h<=3/s and h>=3/s-9/(2s²).
Therefore the alias decays at least exp(-pi² s/3) and both tails
at least as rapidly as a fixed constant times exp(-3s).
The physical bracket width is O(exp(-3 sqrt((N-1)/2))) with
N=2s²+1 positive shifts, no hidden ideal-rim hypothesis.
Using a rational p_s=pi+O(1/s) in q=1+p_s/s instead balances
the two exponents at pi s + O(1).

A finite exact rational fixture favors extra negative k nodes
because their supplement is costlier:
  q=7/4, M_-=40, M_+=28, N=69.
The positive exp series proves h<14/25 and pi²/h>35/2.
The rational exponential lower checks e³>20 and e^(5/2)>12
give admissible delta_bar=4/(12*20^5-1).
Using h/(q-1)<=1 and pi>3.14, the exact Fraction replay gives
physical U−L < 0.00000055 (upper calculation ~5.493e-7).
This is a finite *conditional rational approximation error
integrated over the whole physical measure*. To use it in a
computed numerical period, one must still evaluate the six
outer shape variables, with controlled discretization and
directed coefficient rounding. The many shifted elementary
pair kernels do not automatically give finite-rank moment
traces like the polynomial class; hence the improvement
in certified angular/node error is not a claim about total
runtime or changed fixed-period endpoints.
