# Matched archive compact complement for the finite physical spare tail

Canonical fixed real mixed K5 at Schwinger label 2244343341.
This is the disjoint cover for replacing the incumbent archive
supplier's analytic Fermi terminal seed by the independently
certified small physical spare-height bound. No old upper is
subtracted. Final fixed upper requires the new cold nonnegative
archive output and the unchanged four existing components.

## Exact geometry of the omitted set

In the balanced spare folded Fermi coordinates theta,psi in [0,pi/2]
and their four sign images, set (f=\cos\theta),
(sinh|s|=f\tan\psi). Since the physical polar height is
(R_u=\operatorname{sech}\rho_u=f/\cosh s), one has
[
 R_u=\left(\sec^2\theta+\tan^2\psi\right)^{-1/2}.
]
The base archived Fermi supplier integrates 48 theta and 64 psi
uniform quarter-turn cells except the two final bins. The new table
keeps all original nonterminal bins unchanged and covers the
last bin on each axis by seven intervals obtained by halving
only the terminal remainder successively. At axis frequency n,
those seven intervals in quarter-turn units are
([1-2/(n2^j),1-1/(n2^j)]), j=1,...,7.
The covered (interior) product is
(S=[0,\pi/2-\delta_\theta]\times[0,\pi/2-\delta_\psi])
with gaps (delta_\theta=\pi/(2\cdot48\cdot128)),
(delta_\psi=\pi/(2\cdot64\cdot128)). Sign images complete
the underlying spare sites up to measure-zero axes.
If theta is outside S, R_u<=cos(theta)<=delta_theta; if psi
is outside S, R_u<=cot(psi)<=tan(delta_psi).
The latter is directly bounded by
delta_psi/(1-delta_psi²/2). Both are <1/2000, with an explicit
directed runtime guard. This is a physical polar height,
not one of the two Fermi coordinates itself.

## Certified supplier and unchanged retained masks

The existing folded spare density is
(sqrt f/(2\pi\sqrt2)) times the positive posterior
((1\pm\sin\theta/\cosh s)/2) on each sign.
Generalize the old uniform weight by exact rational interval
width products: quarter-turn fractions Delta_a Delta_b multiply
(pi\sqrt{f_{\rm hi}}/(8\sqrt2)). Every split theta/psi
endpoint has rational quarter-turn coordinate; sine/cosine
ranges use directed half-angle rotations on a separate fine
8192-bin quarter grid, enclosing each exact rational endpoint
by floor/ceil angular nodes. The positive-half psi stratum
stays aligned at pi/4. Each positive term of all four exact
Fermi suppliers is summed only over S. Specifically, old
positive terminal mass seeds are zero, now justified by exact
domain restriction, not by treating terminal physical integrals
as zero. Unbounded retained-Fermi lookup rows still keep their
old complete positive stratum masses. Likewise other fallback
tables give full-domain upper charges and are valid for S by
positivity; their pointwise minimum with newly restricted
Fermi suppliers is therefore correct.

The full retained domain A is the 352 radial annuli in x and y,
each with the old 1024 angular bins and exact CRT convolution.
Keep all old retained masks:
* old9 removes both mode0 and modes>=1 from archive;
* prior pure-mode0 nine and supplemental pure-mode0 twelve remove
  only mode0, never the positive higher-mode correction.
The new archive treats exactly the same retained masks but its
spare domain is S in each. The retained-rim proof covers
(A^c\times\{	ext{all spare sites}\}) unchanged. Existing direct
replacement blocks cover their assigned retained cells times their
entire spare sites (with their own already verified tail charges).
The genuinely unaccounted domain is only the archived retained
sets times (S^c), separated for mode0 and higher modes. Its
unmarked integrand is a positive subintegral of the actual full
J spare domain R_u<1/2000; one bound .000385870014532082 from
the independent integer-only two-sided spare replay therefore
charges both missing modal cases together exactly once.
One may take the outward .000385870014534 for composition.
The terminal bound is allowed to majorize a larger set than the
missing domain. This does not double count any claimed disjoint
contribution; no part of its value is subtracted elsewhere.
In particular do not replace the individually already smaller
terminal charges inside direct blocks with this global charge.

## One cold complement

New source: ht_mixed_K5_archive_exact_spare_complement_20261221.cpp.
Compile g++ -O3 -std=c++17 -fno-fast-math; run:
  ./archive_replay 48 64 32 48 64 960 64 48 32 64 48 960 32 64 0 32 64 992 64 32 0 64 32 992 32 48 0 32 48 992 48 32 0 48 32 992
The previous unrestricted archive remains intact. The Fermi table
grows from 4*47*63=11844 to 4*54*70=15120 sign rectangles, ~28%
more for this supplier only; exact CRT grid and counts of mode
contractions are unchanged. Estimated total cold runtime around
3–4 minutes on the same VM; no parallel heavy job is needed.
Expect possibly different CRT maximum input row sums because the
new nonnegative mass integers differ. All existing no-wrap guards
must still pass; do not require the old six row sums numerically.

Final full upper (after cold output) is the sum of the two new
untouched archive modal ceilings, plus:
  .036867173661350       old9 full direct angular blocks
  .02940040403935940    prior nine pure-mode0 direct blocks
  .03388437320351078    supplemental twelve pure-mode0 direct blocks
  .00302209298225       unchanged real retained-rim charge
  .000385870014534      new full-J physical spare terminal charge
 18.75209428870560      original analytic base.
The diagnostic built-in old rim and printed full-looking endpoint
from the new binary are not used.
