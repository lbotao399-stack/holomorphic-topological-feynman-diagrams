# EXPLICIT ERRATUM: physical K5 half-edge label and affected certificates

Canonical fixed real mixed K5 at Schwinger label 2244343341.
This is a vertex-role correction, not relabeling the two unequal
site densities. Preserve previous record identifiers as provenance,
but do not cite the affected physical constants or surrogate
numerical receipts without this correction.

## Authoritative archived replay and precise source slice

Source [pinned B52 directed replay](../mixed_K5_low_modes_refinement/ht_mixed_K5_mode_zero_B52_directed_replay_20261221.cjs)
SHA 26b2cb3bc47585bd23d134d8473fc65bbfaf90d2dbbce83948ae6ed10f8723ae.
Line 112 assigns ordered site weights [(3,1),(3,2),(1,4)] to x,y,u.
Line 157 processes ordered pairs [[0,1],[0,2],[1,2]]. Lines 174–183
call the exact elliptic beta-mode formula only for i===1, i.e.
the third pair (1,2) = yu; the other two use f(1), ordinary.
Lines 213–215 then form fx from M0[1] (ordinary xu) and the
other spare factor gy=M0[2] (half yu). The independent projected
Finner replay ht_mixed_K5_mode0_projected_Finner_whole_compact_pilot_20261221.cjs
lines 201–202 likewise uses i===1 for half.

Consequently the PHYSICAL fixed mode-zero projected shape is
  F_xy F_xu G_yu
with x=(3,1),y=(3,2),u=(1,4). Some earlier archived approximation proofs
used F_xy F_yu G_xu with those same site densities. Their arithmetic
is meaningful for a different positive weighted surrogate, not the
physical trace. Relabeling x,y would require relabeling their
distinct densities too. The physically authoritative B52 engine
and fixed-period archive never made this interchange.

## Corrected leading coefficients, with exact third-site integral

The three site ideal exponents at (-x,+x,+y) are
  x=(3/2,1/2,1), y=(3/2,1,1), u=(1/2,2,1).
For ordinary defect the dyadic effective shell exponent is
  sigma=8-2(a+b)+min(0,g-3),
where a,b are the paired ideal powers and g=5-2c is the mass
exponent of the third ideal power c. For the true half defect
use sigma=9-2(a+b)+min(0,g-4). The resulting table for the actual
edge roles is
  F_xy: (2,3,4);
  F_xu: (3,3,4);
  G_yu: (3,3,4).
When g equals the intact total distance exponent, retain the
already proved logarithmic shell factor. For separated smaller
radius s all extra shell powers 5-2a+g-alpha are at least 2;
the finite sum over s remains geometric with possible logs.
For the Neumann half residual, directly average the geometric
resolvent defect: (lambda S)^K <= S^K under the positive
Stieltjes measure, so the true half kernel has only chord^-1
singularity times the same Gaussian-type cutoff. For Fejer use
the corresponding true half defect min(1,(n chord)^-4).
For Christoffel the prior half chord coarea and Stieltjes
pushforward thus again has vanishing endpoint density.
The only physical critical ordinary pair is xy at negative x.
The positive-anchor yu now is a half edge, so the prior
positive-anchor ordinary leading term is absent.

At the negative-x critical anchor, the two remaining factors
in the third u integral are F_xu and G_yu. Their exact ideal
coincident product is 1/[sqrt(2)(1+p_x)^(3/2)].
With u density rho_(1,4) and projected Haar d sigma, the exact
conditional star is
\[
 M_u=\frac1{8\pi}\int_{x^2+y^2<1}
   \frac{1-x^2-y^2}{(1+x)^2(1-x)^2(1-y)}\,dx\,dy.
\]
Expand the even y terms. With a_j=(1/2)_j/j!, this reduces to
M_u=(1/2)sum_j a_j/[(2j+1)(2j+3)].
The latter sum equals (1/2) int_0^1 sqrt(1-t²)dt=pi/8, so
M_u=pi/16. No new approximation is made. The physical surviving
pair constants are firstsite 1/4, secondsite 1/8, Euclidean
Riesz convolution constant 4pi², radial Gaussian integral
16pi²/3 (including S4 area), ordinary kernel factor 2 and
two Haar factors pi^-6. Thus prephysical coefficient
(4/(3pi²))M_u, and after 8pi sqrt(pi) normalization
\[
 C_{\rm phys}=2\sqrt\pi/3.
\]
Re-running the proofs with the table above gives:
* Neumann: C_phys/K + O(K^-3/2(1+log K)^2);
* squared Fejer: (2 log 2) C_phys/n² + O(n^-3(1+log n)^2);
* Christoffel/Lanczos: C_phys/n²+o(n^-2);
* unrestricted positive polynomial degree-D physical leading
  minimax 4 C_phys/D², now forced by the single negative-x cap.
The previous mechanism, proof of exact flat Markov–Lukács
minima, Fejer-to-Lanczos ratio, and rational root-exponential
contrast survive; the previous C_* involving the additional
positive-anchor star S, and any physical numerical value
based on that larger C_*, do not apply. The sharper rational
subproblem is not made worse by deleting that term.

## Consequences by artifact family

Withdraw or explicitly label as alternate weighted surrogate
any *physical numerical* receipt produced by Cartesian traces
with G on xu and unpermuted p,q sites. This includes the
prior rational-half directed/midpoint/signed-Hessian compact
Cartesian blocks (their numerical endpoints, not the generic
midpoint argument), compact-square positive lower trace and its
raw comparison, and curved-bank geometric/Fejer/Lanczos trace
side of the aligned comparison. The frozen B52 parent exact
dyadic number is genuinely physical and remains valid, but its
claimed numerical comparison to the swapped-edge trace cannot
be interpreted as a same-integrand comparison. No such wrong
block value was added to the archived whole-period lower or upper.

Correct (rather than discard generic analysis of) the Neumann,
Fejer and Lanczos physical leading-coefficient proof notes,
quantitative remainder statements containing the old C_*,
and unrestricted minimax's old physical constant. General
pair-kernel identities, convexity/positive trace constructions,
odd/even exact polynomial optimization, and geometry-only
compact cubature theorems remain applicable with correct edge
assignment. Any mixed weighted-HS incidence assertion relying
on half xu should be rechecked before a physical citation
(the all-ordinary comparison is independent of that confusion).

The finite conditional Stieltjes/Padé/Fejer angular theorem
for one half edge is edge-generic. Its full physical radial
bounds restore the right role by using y (not x) as the
retained height in the half pair. After certified Busemann
transfer the retained radial majorants are identical and
the remaining retained integration is the same
k(y)=y(1/2+log(1/y)); hence those finite one-half numerical
constants, including the 69-node root-exponential width,
do not increase. The Fejer finite full bound adds one ordinary
retained-retained error, one ordinary retained-spare error,
and one half retained-spare error; retained symmetry likewise
permits the correct assignment with unchanged envelope.
The product height cut R_x R_u is a genuine geometric
subregion with its own valid proof; the also-valid R_y R_u
variant is the one relevant to the physical half pair. Its
finite envelope is identical by balanced retained symmetry;
its leading reduced B_star, and the same proof of remainder,
also agree since the limiting retained measures after the
P3 transfer are identical dnu. Do not justify this by
claiming the original unbalanced physical x,y are identical.

Unchanged physical evidence includes the already directed B52
lower and its exact accepted sparse recompositions (computed
from the correct loops), all exact shared-spare mode-zero
and all-mode positive direct/archive upper blocks, all masks
and whole-period positive upper receipts, exact half-edge
elliptic H/K normalization, standalone quartic scalar slack
in physical m=e^-2h_yu, physical Fermi omitted strip cap and
directed tail bounds. Those proofs use the correct physical
y-u half edge or the full positive J. No modified edge is
silently substituted into any published endpoint.
