# Actual exact dyadic sparse B52 lower refinements

Canonical fixed mixed K5 at Schwinger 2244343341. Two compact x-first
scouts produced real positive lower additions, but too small to
justify a dense full-domain B52 contraction by extrapolation.
No physical upper or coefficient from a deformed tube is used.

Sources (same directory as the archived SHA-checked B52 source):
* ht_mixed_K5_mode0_B52_sparse_x_scout_20261221.cjs,
  SHA 573ff1007516a846a13e1e2aa387d846029dd96764a6df11896251260fae30dd;
* ht_mixed_K5_mode0_B52_sparse_x_joint_scout_20261221.cjs,
  SHA 17626fb8f95a3b9499ac08da9281afa050e41ef56a3b537bc47a7a7bdc508617.
Run either by Node with args 24 64 4. No compiled helper needed.
Cold EXIT0 in 30.0s and 39.4s respectively (shared baseline grid,
52 by 12 directed fixed microquadrature, only specified parents).

Both scripts verify the original archived B52 source SHA
26b2cb3bc47585bd23d134d8473fc65bbfaf90d2dbbce83948ae6ed10f8723ae.
They derive their sparse routines from that exact source using
checked unique splices. Site filters skip only unneeded parents,
preserving global coordinate grid, all selected parent subintegral
order, exact moments, normalization, and box endpoints; the retained
cell order uses the original a*n+b lexicographic ordering.
Child x cells are its four disjoint microgrid quadrants, using the
same original directed summands. The original mode0 pair function
and variance credit loops, normalized Beta table, and f_x,w binary64
values are unchanged. Independent pair-local algebra does not use
the number of skipped rows except as its storage offset. A second
check verifies identical shared y/u byte arrays in parent/child.
The expensive full dot is replaced by exact BigInt reconstruction
of nonnegative binary64 mantissas/exponents on the stated bank.
Both parents and child candidates are exact sums of those explicit
dyadic surrogate products, with the original factor 1/32.
Covariance, finite-support arguments and the normal-dot inequalities
of the archived baseline are otherwise untouched.

The mathematical increment is child lower minus the exact parent
surrogate of the same product leaves, not minus a physical integral
upper. The archived full B52 directed scalar is no larger than
the exact full original dyadic surrogate. Outside any chosen leaves
the physical integral dominates its unmodified surrogate terms,
and inside the child lower is independently valid. Therefore positive
increments safely add to the old scalar. A choice to take selected
rows only affects area coverage, not rounding or validity.

## Explicit two disjoint site-bank results

First scout chooses high site-density ranks separately in x,y,u.
Exact rational endpoint checks ensure entire banks have Rx,Ry>=1/128,
Ru>=1/2000. All 24 x rows improved on the selected 64×64 y/u bank;
use four rows x indices 1227,1228,1226,1175 here. Exact positive
coefficient gain outward lower .0000000001701480647991.
Parent dyadic slice SHA cf16031516f12b6922212a2e238275b5699d54e567688372fa46a82b6744d752,
child SHA 46564d23522eec745bf3efdfce7e9ca65c90873bc59bceeb5ad668dc7bcfee76.
The spare u indices range from 1642 to 2263.

Joint scout ranks the product of the three physical site densities
for a common central bank, then checks exact height cutoff >=1/128
at all sites. Again all 24 x rows improve. Best four yield exact
coefficient gain lower .0000000003567986365916, more than twice
the independent-bank best four. Taking all 24 disjoint x rows on
this bank gives .0000000018340433941262. Parent slice SHA
c911e0fbd89ca3ab0a5f1d73056e87c335d5b5b1c2ec6e0a138bafd00a336470,
child SHA 40a6ba589094f1359f1cf8d5377716185b514719c8b107b70e31a568cc8f9ecc.
Here the u indices range from 1172 to 1541, disjoint from the
first scout's entire u bank. Thus the two actual selected product
domains cannot overlap even if an x or y index repeats.

Sum the gained coefficient lower decimals only once to the
previous directed mode0 .0007185955056620092. Keep separately
verified modes1–7 unchanged; they are positive disjoint modes.
Apply the same normalization to the coefficient sum as before,
and the analytic base once. Direct rational lower pi and integer
square root give the strict improved actual lower
  P+Q > 19.79026094590387.
The physical increase from sparse mode0 refinement is about
.00000285696, scientifically diagnostic but not close to .05.
No scaling from the numerical bank tests is used in the result.
