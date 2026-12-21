# First certified subunit Gaussian widths for the original physical tents

For the actual original compensated DD labels, with the f0=tent_(A/2), g=tent_A exteriors, physical zero-centered Gaussian old1 profile, positive active orientation, and no conductance cutoff, E−2J is strictly positive for every L/A≥39/50 and E+2J for every L/A≥31/50. This neither fills the gap to the separately certified narrow intervals nor excludes a zero there.

The proof reuses the directed native density upper, sign-dependent loss, radial Beta cap and positive mass-preserving comparator of DD_UNCUT_ORIGINAL_TENTS_WIDTH_A_CERTIFICATE.md, with all ten two-dimensional grids reset from 32 to 256 (same corner formula and exact BigInt arithmetic). Their strict outer uppers, in units 10^−6, are
                              b≥0      b<0
 constant bare                8246     3138
 constant Wick                5517     1388
 width bare total            12849    17597
 width Wick total             5517     1388
 width bare tail             25953    10393
 width Wick tail             14999     4610

The scalar loss test is generalized rather than extrapolated. For d=L/A and exterior x=|x0|/A≤1/2, replace R=x by x/d throughout the atom and tail Taylor upper. Every tent monomial moment M_k becomes d^−k M_k, while the logarithmic term transforms by d^−2(ML+M2 log d). The atanh identity gives log d≤2(d−1)/(d+1) for 0<d≤1, a rational strict upper for d<1. At both tested widths, a=4R²≤(50/31)²<3. For the tail alternating series the successive magnitude ratio is a j/[(j+1)(j+2)]≤a/6<1 for j≥1, so the previous upper a/2−a²/12+a³/72 remains valid beyond a=1. For the atom the degree-five Taylor polynomial upper on 1−exp(−a) holds for all a≥0 by the integral remainder. Thus there is no small-argument assumption at either new finite width. Monotonicity is only applied to the exact positive mass-preserving comparator, never to a Taylor polynomial or to the unknown signed response.

The exact replay requires each original constant gap minus its width-loss upper to exceed 1/10000. For orientation, their decimal displays are (gap, loss upper) ≈(.02041454,.02029898) and (.02237254,.02192215). No displayed decimal enters the decision. The known physical positive factor is 5/48. Exterior reversal retains the opposite signs.
