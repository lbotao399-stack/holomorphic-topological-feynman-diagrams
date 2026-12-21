# Raw and normalized source move in opposite count directions on a full gauge band

For every fixed g0 in [1/2,2] the physical signed even-path family has just one strictly positive raw source root ξ_r(g0). Across every positive integer count r, **ξ_r(g0) strictly increases**, while **ξ_r(g0)/r strictly decreases**. This is uniform over the entire gauge band, not sampled gauge points. It survives one **shared** physical perturbation of the 11 nongauge held widths and nine old zero-sum charge coordinates within the prior raw radius 10^(-1089); the old numerical source is not recalibrated as exterior widths change. More generally it holds for all shared changes of the 36 normalized triangular monomial coefficients by at most 10^(-9), with the universal cube moment operator unchanged. The all-count coefficient phase and the axis witness brackets ensure that this gauge band lies strictly between the first and second entries even after these perturbations. No statement about adjacent crossings near the critical low gauge or other gauges is needed.

Let t=1/r, y=1/g0, h=ξ_r/r+y, and F(t,h,y)=G_t(h−y,y), with the notation and signed normalization of the preceding threshold proofs. The entire range y∈[1/2,2] corresponds to the gauge band. The signed polynomial F is obtained by expanding the exact centered cube moments, not by treating noninteger r as a distribution. At a simple zero F=0 the implicit derivative is
  d h / dt = −F_t/F_h,
  dξ/dr = h−y + t F_t/F_h,
  d(ξ/r)/dr = F_t/(r² F_h).
For large boxes in (t,h,y), direct sign tests on F_h and (h−y)F_h+tF_t are unnecessarily weak. Instead compute the polynomials
  E1=hF_h−6F,
  E2=h[(h−y)F_h+tF_t]−6(h−y)F.
At an exact zero F=0, E1=hF_h, and dξ/dr=E2/E1. This root-conditioned subtraction is algebraic and has no effect on the true derivative. It cancels large common degree-six height terms before any interval enclosure. For each of the seven whole reciprocal-count cells [4,5],[5,6],[6,7],[7,8],[8,12],[12,16],[16,∞), use two exact signed endpoint witnesses in h and the three strict tensor Bernstein controls E1<0, F_t>0, E2<0 across the entire h bracket and gauge band, retaining the affine shared inputs. Height signs give a root; the downward derivative at every bracket root guarantees uniqueness there (a second downward crossing would require a non-downward zero between). At common integer endpoints the branch coincides with the unique physical positive root, so the analytic pieces glue for all real r≥4 in the formal interpolation. There is no assumption that this formal interpolation computes a graph at noninteger count.

The resulting uniform bounds for the formal root branches (and hence adjacent integer differences) are
  0.107 < dξ/dr < 30.842,
  1.958 < −r² d(ξ/r)/dr < 107.914,
for all r≥4 throughout the stated gauge band and coefficient box. Thus successive raw increases are between the first two constants; successive normalized decreases are between the latter two constants times 1/[r(r+1)]. These are deliberately broad exact rational bounds, not asymptotic estimates or optimized rates.

For r=1→2,2→3,3→4 avoid formal fractional-count continuity. Enclose h_r in one uniform directed h bracket. To compare raw ξ, set
  h_equal = y + r/(r+1)·(h_r−y).
It represents the **same raw** ξ in the next count and stays above y. The exact subsequent-count polynomial F(1/(r+1),h_equal,y) is strictly positive throughout the source-root bracket, so its sole positive raw root lies strictly to the right. To compare normalized ξ/r, instead evaluate at h=h_r; the next polynomial is strictly negative there, so its normalized root lies strictly left. These substitutions, and all their Bernstein signs on the full box, use the same physical parameters on both counts.

Replay with Python standard library: python finite_gauge_portable.py axis_exterior_portable.json (requires the sibling axis_exterior_portable.py). The compact JSON preserves the exact affine coefficients and directed primitive boxes, not just independent intervals for the finished coefficients. Its provenance is the accepted scalar T0, T1, O5, and the frozen pure-count/jet boxes used in [the shared exterior threshold proof](README.md); the solver does not evaluate any raw lattice or integrate any new widths. The ratio formulas and endpoint comparisons are evaluated in exact rational arithmetic. Floating diagnostics can be ignored.
