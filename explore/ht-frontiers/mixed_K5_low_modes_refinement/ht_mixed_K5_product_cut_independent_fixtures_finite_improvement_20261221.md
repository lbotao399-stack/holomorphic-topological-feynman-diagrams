# Independent normalization fixtures and sharper finite product-height tail

Canonical 2244343341 actual real mixed K5. Scope: the reduced
physical product-height coefficient and true positive finite omitted
subregions. No full-period endpoint is changed.

## Two independent checks of the reduced coefficient conventions

The k=j=l=m=m'=0 term of the positive beta series can be computed
without beta recurrences. Directly take the leading factors of the
Fermi denominators and distance kernel on the two sites. They are
the products of elementary separate integrals
   ordinary: (1/(8pi)) int_{-1}^1 (1-t²) dt
                        * int_R sech² q dq = 1/(3pi);
   starred:  (1/(8pi)) int_{-1}^1 sqrt(1-t²) dt
                        * int_R sech q dq = pi/16.
There is an overall 1/2 in exp(-h) from its first cosh-power term.
Thus the exact fixture equals 1/96. Independently importing the
Fraction replay and checking partial(0,0,0,0) gave exactly 1/96.

For the directed two-site reduction replace only e^-h by the test
kernel exp(-|q-q'|), preserving every star and ordinary density
as well as the two equal/opposite sign multiplicities. The
result is known analytically from the convolution of exact q
marginals in the physical product-height note:
  physical fixture =
   sqrt(pi)/2 * [pi²/16+5/4+7 zeta(3)/8].
Summing zeta(3) through 100 and bounding the rest by 1/(2*100²)
puts this figure strictly in (2.586547887230051,2.586586659658041)
up to the displayed decimal rounding. The rational check against
the directed interval used exact endpoint fractions directly.
The archived variant
ht_mixed_K5_product_cut_Bstar_q_only_fixture_20261221.cpp
retains the same dyadic mass enclosures and all four analytic
omitted charges, which remain valid (they already bound via the
same exp(-|q-q'|) kernel). With -O3 -std=c++17 -fno-fast-math and
arguments 32 16 1 16 it returned
[2.074773541155873,3.2565378923652712], containing the exact
fixture interval and excluding half and twice the fixture value.
This is a normalization/multiplicity audit, not an independent
full reevaluation of the physical H kernel.

## Improved finite product height omission

Split the actual event {R_x R_u < k} at R_x=e. On R_x>=e it is
contained in ordinary spare event R_u<k/e, so charge the validated
finite spare one-height theorem evaluated at k/e, not an asymptotic
coefficient. On R_x<e use the retained-balanced marginal
D0 k0(x)[A+C sqrt(r)+E r] dx dr where k0(x)=x(1/2+log(1/x)).
These two charged physical target sectors are disjoint prior to
majorizing the high-x sector by the spare-only event.
The low-x charge is bounded above by
\[
 D_0\{ A k e(3/2+\log(1/e))
  +(2C/3) k^{3/2}\sqrt e (5+2\log(1/e))
  +(E/2) k^2(1/2+\log(1/k)+\tfrac12\log^2(1/k))\}.
\]
The first two terms use min(1,k/x)<=k/x and integrate x over (0,e);
the last term reuses the exact full x integral at power two. The
underlying bounds D0<161,A<.354,C<.380,E<.485 are as previously
verified. The new replay uses the old integer interval upper
function pinned by its SHA, direct interval log(1/e), and safe
log(1/k)<(7/3)*(-log10 k) for the given decimal powers.

Run
  python3 ht_mixed_K5_product_cut_improved_finite_replay_20261221.py
beside the immutable ht_mixed_K5_finite_spare_integer_replay_20261221.py.
The exact dyadic outputs, rounded upward, are
  k=.0001, e=.08: low x .001963988363318858,
      high x .001235581237495156, sum .003199569600814014 < .00321;
  k=.00001, e=.0625: low x .000155803654495856,
      high x .000107434735726916, sum .000263238390222771 < .000264;
  k=.000001, e=.0625: low x .000015330152837662,
      high x .000009905265508958, sum .000025235418346620 < .0000253.
These are improved actual **finite-cutoff** upper bounds for
mode0 and the full positive moving kernel. The improved asymptotic
coefficient interval is not treated as a finite-error certificate.
