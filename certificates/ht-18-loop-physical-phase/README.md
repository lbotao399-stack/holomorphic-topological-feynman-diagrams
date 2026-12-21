# Actual 18-loop fixed-exterior phase

Use the signed fully integrated even-path fixture with r=5 (ten attached paths). The 25 independent all-positive original time widths in the reduced integral are the 20 path widths, the old return width, and the four old active widths. Other old exterior parameters stay at the prescribed fixture; this is not an integral over those additional fixed parameters. The signed normalization is the previously proved nonzero prefactor relating the physical integral to Q=−F. At g0>0 and fixed source ξ>0 it leaves zeros, their multiplicities, and their coordinate slopes unchanged. The pure old-master polynomial is P(z)=10^28·5^(−7) Q(5,5z,0). The exact unrestricted cube moment identity is
  G(w,y)=E P(w+yX),  w=ξ/5, y=1/g0, X=(U1+…+U10)/5,
with independent standard uniforms as an equivalent representation of the original-width measure, not a parameter sampling procedure. In particular E X=1, support [0,2], and P(0)=J−(4824/15625)T1. The signed aggregate retains every source slot. No midpoint is substituted for any unknown coefficient.

The exact inputs are r5_affine_conditional.json SHA 709422610b1b4dff20eca8c2bb806964de94f75fde85081a8dc24b19089e2d00, slope_refit.json SHA e13ee0227c944eab5a88b968bfb260525fd6128428f6e2247bb8cf21556bae19 and intercept_refit.json SHA 1a93a2141f7c4cba515807d95dafec2239f8e583afee0fb763f691189a8359a9. The refits reuse accepted centers, replacing only the certified error budgets. They are supplied as directed inputs, not newly computed herein. The exact fractions therein satisfy the outward bounds T1 in (1.72261976844922,1.72334808044805), J in (.5310433544,.5312682505); tighter exact endpoints are used for the replay. The coefficient rows are shared affine forms in the pinned primitives, always combined before applying support bounds.

## Strict gates and exclusion of any third root

Write d=1/250, e=21/4, B(y)=G(0,y). Exact tensor Bernstein positivity checks:
* P(0)<0; P′>0 on [0,3d]; P>0 on [d,6]; P′<0 through [6,∞); P(7)<0. Thus the unique negative-to-positive raw crossing is below d, and the unique positive-to-negative crossing lies in (6,7). The degree-seven coefficient is strictly negative by the reciprocal derivative at zero.
* B′>0 on [0,d], B(d)>0. For 0<y≤d, 0≤w≤d, the arguments lie in [0,3d], so G_w>0 and G_y>0. Moreover G(d,y)>0 from P>0 on [d,3d].
* G>0 throughout 0≤w≤d, d≤y≤e.
* G_w,G_y<0 on 0≤w≤d, y≥e; the check is u^6 times the original derivatives at y=1/u. B(e)>0 and B(7)<0.

For w≥d, any zero must straddle the upper sign change of P, since the argument is ≥d and cannot see its lower sign change. For fixed w,y the density in z is y^(−1) f((z−w)/y), where f is the ten-uniform scaled sum density. The translate and scale score inequalities below imply that at a zero both G_w<0 and G_y<0: the scores are −(log f)'(x)/y and −[1+x(log f)'(x)]/y, with the translate score strictly increasing, and the scale score nondecreasing and strictly increasing outside the first density piece. Subtract the score value at the unique positive-to-negative crossing; the resulting product with P is nonpositive everywhere and strictly negative on positive measure. If the crossing lies in the first piece where the scale score is constant, the support still includes interior density pieces to its right, where the score strictly rises. Derivatives of the support contribute no boundary term because f vanishes at the endpoints, and the score product with f is integrable there. At most one zero can be downward-simple in the upper strip, since a second one would require a non-downward zero between them. Also G tends to −∞ for fixed y as w→∞.

Now y_L∈(0,d) is the sole low-strip axis zero; if y<y_L there is exactly one simple lower zero in (0,d). For y_L≤y≤d no such zero occurs; at equality the axis point is not positive. For d≤y≤e the whole small-w strip is positive. For y≥e the small-w strip strictly decreases, and B has its sole further zero y_H∈(e,7). When B>0, the sign at w=d routes the sole upper root to the small-w interior, to w=d itself, or to the upper strip, exactly once. When B≤0, no positive root occurs in either region. (For y≤e, the upper root exists since G(d,y)>0.) This rules out all internal folds and third roots. Both positive branches are simple, and dξ/dg0=5G_y/(g0² G_w)>0 on each, using the explicit strip signs or the upper-score argument. No exact locations beyond the directed brackets are asserted.

## Exact endpoints and replay

The two strict cutoffs in increasing g0 are g_first=1/y_H and g_second=1/y_L. Positive-root count is 0 for g0≤g_first, 1 for g_first<g0≤g_second, 2 for g0>g_second. Directed outward brackets are
  g_first in (0.17287038330, 0.18060123516),
  g_second in (291.79981521, 514.86989416),
  sole positive ξ at g0=1 in (27.31680404, 28.77430176).
The companion log gives exact rational y and ξ bounds. The endpoint isolator uses ordinary rational bisection only to find uniform strict outer witnesses, not to assume interval-envelope root uniqueness; uniqueness is the preceding theorem. Decimal diagnostics may be disregarded.

## Independent compact replay

Run `python3 replay.py phase_inputs.json` and `python3 replay_scores.py 10`. The first uses outward-rounded dyadic versions of the pinned affine bounds and exact shifted-power Bernstein conversion; all sign decisions are rational. It verifies the criterion and numerical phase witnesses from these inputs, not a fresh reconstruction of the raw integral. The primary replay separately used the immutable exact directed boxes and agreed.

For the second replay take the unscaled ten-uniform sum x, with density proportional on each unit interval to the truncated-power spline f. The signs needed are L=(f')²−f f''>0 and x L−f f'>0. The first is strict on the first density piece f∝x⁹, where the scale expression is zero and the scale score is constant. The exact spline proof checks both strict interiors of the other unit pieces on the left half; the Bernstein coefficients are nonnegative with at least one positive per certified cell. On the right half, reflection gives L>0 and f'≤0, so x L−f f'>0. The spline and its first derivative match at all interior knots. Rescale x by five for the stated X; the monotonic score signs are unchanged. This also justifies strict negativity of the scale derivative at every upper-branch zero despite the first-piece plateau.

Directed integration provenance: 916 exact tiles, 14,641 rows, 83,521 signed controls, four off-grid width/prime checks and their independent count holdouts. The accepted signed tensor SHA is 4a933d518d111f135545c27f3a89328dd8612fbe85699fd7f71a8d8310af0f83 and the original directed slope box SHA is 40b62e18cf454ea50611ab78cbb3d119780975f46219f5e499467751ef3d13c1. The proof-only slope and intercept refit bounds are pinned above.
