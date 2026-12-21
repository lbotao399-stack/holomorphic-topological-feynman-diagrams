# Cold Fejer audit, explicit finite physical error and hybrid lower

> **Physical edge assignment correction.** The pinned physical implementation uses the half edge on `y–u`, not `x–u`, with ordinary edges `x–y` and `x–u`. The old two-critical-pair constant below is not certified for that physical assignment. This file is preserved as provenance for its stated edge assignment; see [the correction and scope](PHYSICAL_EDGE_ASSIGNMENT_ERRATUM.md).


Canonical fixed real mixed K5 2244343341, exact positive physical
moving mode zero. This audits the sharp Fejer theorem
ht_mixed_K5_mode0_Fejer_sharp_global_coefficient_20261221.md
and gives an independent finite numerical envelope. No whole
period endpoint or archive mask is changed.

## Cold checks of the sharp local/global theorem

For degree 2n-3 squared-Fejer lower with n>=2, the residual is
D_n(S)=[sin(n theta)/(n sin theta)]^4, sin(theta)=sqrt(1-S).
It is between zero and one for S in [0,1]. Both ordinary and
Stieltjes half approximants are therefore genuine nonnegative
pointwise polynomial lowers; averaging each pair independently
and telescoping their positive product is legal over the entire
physical disk, with no signed cutoff restoration.

The critical model uses dimension-five Riesz convolution at each
of the two known ideal common-anchor pairs, convolving density
powers of sum 3 to leave |z-w|^-1. Multiplying by the ordinary
kernel |z-w|^-2 and five-dimensional radial measure leaves exactly
the radial factor r dr (not r² dr or transverse disk measure).
Two integrations by parts yield
int_0^infty sin^4 x/x³ dx = int_0^infty (cos(2x)-cos(4x))/x dx
=log 2 (the last follows, e.g., with Abel damping and frequency
integration; boundary terms vanish). Thus the Fejer radial moment
is 4 log 2, versus Gaussian radial 2, preserving every other
critical physical prefactor. Away from critical sectors the earlier
caps and independently lifted defective edge bound the positive
full trace; no angular RMS integration over a fabricated shared
orientation is used. On comparable critical shells the oscillation
error Cr²(1+nd)min(1,(nd)^-4) integrates with d² dd in dimension
five, producing r² n^-3 log(2+nr) before the first-site and
weight factors; after those factors it is r n^-3 log(2+nr),
summable. The critical third-site r(1+log1/r) modulus is the source
of the aggregate n^-3 log²(n). No sign of the remainder is assumed.

## Pointwise finite conditional relative bounds

On any projected pair set a=1-A-B>=0, b=2B=R_iR_j and
alpha=n sqrt(a). With t=sin(theta_angle/2), the S^3 law is
(16/pi)t² sqrt(1-t²) dt and 1-S=a+b t². The ordinary relative
error averages D_n under the t density tilted by (a+b t²)^-1.
Replacing that tilt by its a=0 version decreases t in
monotone likelihood-ratio order. Bound D_n before this step
by its decreasing envelope min(1,[n²(a+b t²)]^-2), keeping a
inside the envelope itself. At a=0 the normalized tilt is
(4/pi)sqrt(1-t²) dt. Extending the positive upper integral
to infinity and substituting w=n sqrt(b)t gives
\[
 d_F \le \min(1,\frac{16}{3\pi n\sqrt b}\min(1,\alpha^{-3}),
                   \alpha^{-4}).
\]
The scalar integrals used are int min(1,w^-4)dw=4/3 and
int_0^infty (alpha²+w²)^-2 dw=pi/(4alpha³) for alpha>=1.
For the half defect the positive Stieltjes mixture gives a
pointwise relative majorant by that same residual envelope
since 1-lambda S>=1-S. Its tilt after both original weights
is (a+b t²)^-1/2; the analogous a=0 law is
3 t sqrt(1-t²)dt. The scalar integrals are int w min(1,w^-4)dw=1
and int w(alpha²+w²)^-2dw=1/(2alpha²) for alpha>=1. Hence
\[
 d_G \le \min(1,\frac{3}{n^2 b}\min(1,\alpha^{-2}),\alpha^{-4}).
\]
Ignore a zero denominator term in a minimum (infinite bound).
At b=0 these formulas reduce to the direct separated
min(1,alpha^-4) by continuity. These are usable finite
multipliers for any directed positive physical block upper.

## All-radii finite error after explicit radial integration

After exact Busemann transfer discard the two residual positive
transfers bounded by one, J0<=pi/4, and bound the retained xy
distance factor by min(x,y)/max(x,y) in their radial heights.
The two retained height densities are bounded by 2^(-1/4), the
spare density by 1.219, and its integrated mass by .425, using
the proven balanced profiles. Thus the physical prefactor and
density constants are <54 for the xy defect after spare marginal,
and <154 for either spare-attached defect after remaining retained
height integration. For the latter the remaining retained weight
is k(s)=s(.5-log s), from integrating the retained xy min/max
ratio. For radial pair values r<=s it satisfies k(r),k(s)<M=.61
and k(r),k(s)<=s(.5+log(1/s)+g) with g=.368>1/e.
The first follows by maximizing, the latter by
r log(s/r)<=s/e.

For the selected defective pair, a is one quarter the squared
projected spherical chord, so sqrt(a)>=|s-r|/2. Sum both radial
orders. On s<1/n use relative defect<=1, yielding <=1/(2n²)
after the xy min/max and <=M/n² for either spare pair.
On r<s/2 use min(1,(4/(ns))^4) and integrate geometrically:
 int_0^infty s min(1,(4/(ns))^4)ds=16/n².
This gives <=4/n² after both xy orders, and <=16M/n² for
either spare pair. Overcounting s<1/n by this safe majorant
is permitted; no overlapping lower is formed.
On s>=1/n and s/2<=r<=s, sqrt(b)>=s/sqrt2. The ordinary
relative expression integrates the separation decay to at most
3/n since int_0^infty min(1,(n delta/2)^-3)d delta=3/n.
For half use b>=s²/2 and integral 4/n with exponent two.
After integrating s, use c=1.7>16/(3pi), t=1.415>sqrt2,
M=.61, g=.368 and L=log n to get the explicit total error
\[
\begin{split}
E_n \le {}&
 54(4.5+6ctL)/n^2
 +154[17M+6ct(1.5+g)]/n^2\\
 &+154\left[17M/n^2+48((.5+g)L+L^2/2)/n^3\right].
\end{split}
\]
Here the three terms bound ordinary xy, ordinary yu, and half
xu in the physical conventions. Telescope or use
1-product(1-d_e)<=sum d_e to obtain full mode-zero deficit.
All constants above are outward. For dyadic n the attached
arithmetic uses log n<.7 log2_integer(n), bounding total by
.049075 at n=512, .012651 at 1024, .003272 at 2048 and
.000848 at 4096. These are rigorous finite no-cut estimates,
deliberately coarser than the sharp asymptotic; such ranks do
not make full signed polynomial trace efficient by themselves.

## Positive hybrid engineering option

For any integer K>=0 replace D_n(S) by S^K D_n(S), and use
[1-S^K D_n(S)]/(1-S) as the polynomial ordinary lower, with the
same positive Stieltjes mixture for the half lower. Polynomial
divisibility at S=1 and nonnegative pointwise ordering are exact.
The new lower is at least both the K-term geometric lower and
the squared-Fejer lower at each S, strictly removing the
Fejer-only high-separation error wherever S^K is small. Its degree
is 2n-3+K and all finite Fejer error bounds remain safe.

If K=o(n²) the sharp leading coefficient is unchanged by the
same tangent DCT (S^K→1 under fixed n^-1 scaling). In fact
K=O(n) preserves the previous quantitative remainder:
in a critical tangent Riesz integral the extra factor
1-S^K<=min(1,K d²/4) after rescaling gives at most
O(n^-2 (K/n²)(1+log(n²/K))) for 1<=K<=n². This follows by
splitting radial sinc⁴ decay at n/sqrt(K) in the rescaled
coordinate; all chart and noncritical errors are still bounded
by the previous Fejer errors. Fixed or sublinear extra degree
can therefore improve separated cells without losing the
near-coincidence acceleration. No adopted global numerical
bottleneck improvement or new archive mask is inferred.
