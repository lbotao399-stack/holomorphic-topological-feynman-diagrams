# The old b≈1.4 minimum fold continues to its own t=0 endpoint

The previously named older minimum fold through b=1.4, t≈.4082357403, xi≈−5.2099689921 is the same analytic minimum-fold graph as the independently certified algebraic t=0 endpoint near (b,xi)=(1.591563461790617,−4.425813297050961). The identified physical segment is a graph b(t),xi(t) for every 0<t≤.41, with the stated continued endpoint at t=0. The proof does not classify the whole older component beyond .41, or try to identify it with the small-ratio asymptotic fold. It is already known to be a different connected component from the completed large cusp component.

## A phase weight that preserves folds

Work with the corrected physical normalized source F_s, positive pin factors only, and set J=e^(−4xi/25)F_s. This positive phase weight preserves all source zeros with multiplicity. At a saddle, signs of J_xixi and of F_s,xixi agree, because F_s=F_s,xi=0. The root-bracketing and curvature combinations for J are respectively D=25 F_s,xi−4 F_s and E=25 D_xi−4 D. This phase weighting is only for the continuation fences; it does not replace the e^(−xi) density transform used to control all real roots.

The exact corrected numerator uses the raw rectangular coefficient times (1−qx)^2 over the common kernel (1−qx)^(-3/2); the replay checks this directly against the shifted p-specific form. Center the tilt at qx=.3 and the phase at xi=−5. Use degree 60 centered tilt, degree 55 fixed factor exp(−5xw) and degree 22 moving phase series exp((xi+5)xw). All phase and first pin derivative errors entering the signs are covered by an explicit rational guard <10^(-6), after exact arcsine/uniform moments and integer tensor Bernstein conversion.

## Identifying the old branch

The five strict overlapping fences are listed as (t; b; xi):
- [0,.08]; [1.54,1.605]; [−4.95,−4.00].
- [.08,.16]; [1.50,1.56]; [−5.20,−4.10].
- [.16,.24]; [1.466,1.52]; [−5.35,−4.20].
- [.24,.32]; [1.432,1.485]; [−5.50,−4.35].
- [.32,.41]; [1.395,1.455]; [−5.80,−4.45].

On each fence the exact tests give D<0 at its left phase, D>0 at its right phase, and E>0 everywhere inside. Also F_s>0 throughout the phase interval at the high-ratio edge, and a fixed interior phase gives F_s<0 at the low-ratio edge. An independent bulk Bernstein sign gives F_s,z<0 on the full enclosing box with z=1/b, hence F_s,b>0. Every pin thus has a unique strict J minimum inside the phase fence, and at fixed t its height increases strictly in b. The opposite ratio signs produce exactly one ordinary minimum-fold crossing inside each fence. Adjacent fences share their t edge and overlap in both b and phase. The two phase intervals have strictly increasing J' on their union at shared b, so the minima coincide. The monotone ratio crossing then agrees as well. The recovered exact local t=0 endpoint lies in the first fence, and the independently verified old b=1.4 saddle lies strictly in the last fence. These exact overlaps identify the full continuation.

## Scoped full-real uniqueness and counts

For b≥1.44 every chart pin is in the already certified density-one-change region: the pure density part of the below-threshold bridge remains correct, and above b_sh density is strictly decreasing. The separately supplied density replay closes [1.395,1.44]×[.30,.41] using exact slope signs outside rational anchor intervals and a strict negative anchor plus all possible positive rise. Thus every actual continuation pin has at most one density sign change. The constant C is uniformly positive there: for b≥1.4 this is immediate from its known upper crossing being above .81 (or absent). For b∈[1.395,1.4), check b=1.395,t=.30 using the exact A+B m formula and monotonicity of the lower crossing. Here q<2/5, B>0, and m<5/9: the tilted mean's increase above 1/2 is bounded by the Lipschitz constant of (1−qx)^(-1/2) times the arcsine variance 1/8, with the zeroth moment at least 1, giving the strict upper bound 5/9. Direct rational substitution gives A+5B/9=−287247983/600000000<0.

The signed-density Laplace transform and separated tails now cap real multiplicity at three. At each verified ordinary double minimum, opposite tails force precisely one further simple real zero; hence this fold is the only finite multiple zero at that pin. For nearby pins at fixed t, the ordinary minimum lowers as b decreases and rises as b increases through the fold. This gives three simple physical roots just below the fold ratio and one simple physical root just above it, with the existing simple root persisting. These are full-real **local** counts at the verified graph, not a claim excluding every other possible fold at different ratios or phases elsewhere in the wide fences.
