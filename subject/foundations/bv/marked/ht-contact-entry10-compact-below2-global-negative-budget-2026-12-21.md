# Final entry-10 gap: exact disjoint masks and one-sided budget

All remaining original vertex positions lie in
1/8<=ordinary distance<2 and opposing focal distance>=1/8. At
each physical vertex assign type O if its distance to zero is below
1/2, type P if its distance to p is below 1/2, otherwise type N.
The O and P open balls are disjoint; choose any consistent null
boundary convention. Their Cartesian pair classes OO, OP, ON,
PO, PP, PN, NO, NP, NN partition the complete residual. There is
no excluded relative collision tube here; the earlier absolute
tube bound can only be used by explicitly cutting it out. No
already signed region has both ordinary radii strictly below 2.

Case geometry (all stated y intervals are true retained masks):
- OO: both ordinary zero radii in [1/8,1/2], full angular spheres.
- PP: use common translated frame based at p, original numerator
  translated exactly, both marker radii in [1/8,1/2], full spheres.
- OP/PO: use original zero frame. The active O sphere has ordinary
  q in [1/8,1/2], full angle. The other ordinary radius a lies in
  [1/2,3/2], marker distance in [max(1/8,|1−a|),1/2].
- ON/NO: use original frame. Active O like above; inactive a in
  [1/2,2], marker distance in [max(1/2,|1−a|),1+a].
- PN/NP: common translated marker frame. Active P like OO around
  marker; inactive marker radius a in [1/2,3], original ordinary
  distance in [max(1/2,|1−a|),min(2,1+a)]. The upper clip is
  essential; dropping it would count an already integrated exterior
  of this residual.
- NN: both original radial distances in [1/2,2], each opposing
  distance in [max(1/2,|1−a|),1+a].

The simple sufficient sign criterion is

  covered lower 0.00128882838 + sum of the nine rigorous lower limits > 0.

Use finite-prefix lower minus certified absolute angular tail on each
class. A significant overestimate of the true negative occupation is fine;
do not use the exploratory estimate or a signed value from a different
mask. To form a nonnegative negative budget, sum max(0,−L_i), where L_i
are the class lower limits. It suffices if that more conservative budget
is also below the covered lower. Avoid treating any angular tail budget
as an integrated new class.

The active smaller focal radius is the label in adjacent prefix/tail
checkers; the larger same-focus physical radius is the label in the
same-focus prefix checker. The same-focus tail checker instead labels
the smaller side, and its two absolute errors can safely be summed
regardless of that label as long as both are counted exactly once.
NN prefix uses larger ordinary radius outer coordinate, both labels.

## Verified coherent tails for adjacent masks

The same pre-Haar rank-one bound as in the NxN note applies with independent
active and inactive radial norm tables. For pN/NP, swap the ordinary and
marker arguments of the exact local |U|²,|V|² polynomials before computing
the angular integration Jacobian b/(2a) in marker-centred coordinates.
For the z and top prefactors, the original radius is bounded by 1+a in
those shifted coordinates. Keep the physical-u norm factor from U and
the physical-v norm factor from V even when active sphere is physical v.
The Fourier projector acts about the chosen focus on both vertices and
the inactive polar mask is in the tested local norm. Radial weights are
bounded by rational rectangle integration and weighted Cauchy as in NxN.
These tails are rigorously absolute for the full specified classes.

Replay `ht-contact-entry10-compact-below2-adjacent-coherent-tail-2026-12-21.py`
with class and resolution `0p 4 12`, `0N 4 12`, `pN 4 12`:
- OP and PO at L6: 2.5768848384750e−6 (active u), 4.4662607429120e−6
  (active v).
- ON and NO at L6: 6.8017810201151e−6 (active u), 1.3097979689436e−5
  (active v).
- PN and NP at L8: 8.8984404256344e−5 (active u), 9.4720736761220e−5
  (active v); at L22: 1.0747790346951e−5 and 1.1245548977690e−5
  respectively. These are far sharper than the termwise projected
  angular bounds for these translated classes.
- NxN L10: <=0.001167846888526, L12 <=0.000895448846747, from
  the separate exact coherent checker. That entire tail is charged
  once across the two orientations.
- Same-marker PP L30 angular tail <=1.55520029453e−6 for both
  orientations, via the earlier exact analytic single-side tail.

Running the deliberately lower-cutoff adjacent prefixes is an economical
negative-budget shortcut. Higher cutoffs may sharpen the final tables
but are not separate geometric claims. The verified tails alone are
not enough to claim a positive sign, because the large retained
signed prefixes and full PP have not yet completed.

## Whole same-focus negative budgets without angular truncation

For OO and PP, an independent bound covers the full signed integral
of each whole class without waiting for its finite angular prototype.
Before Haar averaging the exact source contributes
z_p z_u(z_u+z_v)(t_u−t_v) U(u)V(v)/|u−v|. The coordinate t is a unit
linear projection, so |t_u−t_v|<=|u−v|, exactly cancelling the Coulomb
singularity in the absolute bound. Since |z_p|<=1, use the two terms
`|z_u² U| |V|` and `|z_u U| |z_v V|`. Take exact coherent averaged
local square norms for all four factors, including the explicit
z weights inside the norm (do not replace them by radius bounds).
Each norm is integrated exactly on radial/focal cells with the
physical radial measure a² da and normalized polar measure b db/(2a),
then divided by the squared positive star denominators using their
cell corner lower bounds. Positivity is from the exact Haar coherent
norm. Cauchy first over Haar and then over the separated local
spatial measures bounds the original absolute integral; no angular
or radial sign is assumed. Use radial-cell physical volume
(A³−a³)/3 in each Cauchy factor, sum cells, then multiply the U and V
bounds for each rank term and overall normalization 1/32.

In PP the ordinary and marker arguments to the local norm polynomials
are swapped. Importantly |t_u−t_v|<=|u−v| uses the unchanged *difference*
and is still valid in the shifted marker frame. The original factors
z_u and z_v are not replaced by shifted coordinate factors: their
weighted norm polynomials are computed in the original frame before
swapping distance arguments. Full sphere included; no collision tube
removed in this bound. These are complete signed lower/upper kernel-free
budgets and remain valid whether or not the separate finite-prefix
prototype eventually sharpens them.

- OO absolute mass <=0.000228262534898237.
- PP absolute mass <=0.000494971452936927.

Exact replay ht-contact-entry10-compact-below2-same-focus-kernel-free-budget-2026-12-21.py,
arguments `0 8 16` and `p 8 16`, respectively.
The two entire symmetric intervals [-budget,+budget] are conservative
substitutes for class values in the global signed test. Never add the
separately computed same-focus angular tail or finite prefix to these
same intervals; take a tighter replacement if one is ready.

## Completed NxN double-mask signed class

Use exact finite angular L10 and the guarded ordered Volterra triangle
with original ordinary radii in [1/2,2], full true focal mask
b,d >=1/2 and their physical triangle constraints. Radial charts use
the lower endpoint max(|1−a|,1/2), with a=3/2 in the cut list;
all upper endpoints are 1+a. Coordinates and affine angular
Jacobian are kept inside the exact guarded nodal moment. None of
the radius-half focused classes intersects this chart away from
null boundary seams. The older radius-2 square also does not overlap
these radii below 2.

Guarded finite angular prefixes (all ordered cells complete):
- Larger physical u [0.0003468685826470044,0.0004113217782748052].
- Larger physical v [0.0002215647628359292,0.0003739038280495890].
Subtract/add the verified **rank-weighted** whole NxN angular omission
<=0.000322017240028554 once, not separately per orientation.
The signed NxN net interval is
**[0.0002464161054543795,0.0011072428463529485]**, hence strictly
positive. Its upper bound is intentionally conservative.
This is a new covered geographic class; any alternative higher-degree
NxN prefix uses the same domain and must replace it, not be added.

Replay ht-contact-entry10-compact-below2-unfocused-NxN-coarse-guarded-prefix-2026-12-21.py
arguments `10 22 u/v 18 NxN 0`; angular checker
ht-contact-entry10-compact-below2-unfocused-rank-weighted-tail-2026-12-21.py
arguments `4 12`, using its L10 line. Add the two true finite prefix
intervals and one angular omission. The guarded quadrature is the
earlier exact rational node interpolation plus angular Cauchy proof,
now with ordinary rather than reciprocal radial ordering;
the same-radial triangle's outer variable is the larger physical radius.

With NxN counted, the subtotal of independently positively/signed
covered prior regions and NxN is [0.00153524448,0.00330079956].
Charging the complete independent OO and PP kernel-free negative
budgets (instead of waiting for their narrower runs) still leaves
positive balance >0.00081201049 before the six adjacent signed
orientations. Neither adjacency nor the collision tube has yet been
counted in this interim subtotal.

## Completed guarded adjacent prefixes so far (low-cutoff route)

The completed inactive/active rectangles use the explicitly stated
half-focus masks and both coordinate Jacobians. The low prefix replay is
ht-contact-entry10-compact-below2-adjacent-classes-guarded-prefix-2026-12-21.py
arguments L, radial Gauss count, active physical label, angular Gauss count,
class. Use the coherent omissions listed above, not the older termwise
omissions. These low-cutoff prefixes are not additional to eventual
higher-cutoff replays of the same geometric class.

- ON active-u, `6 18 u 18 0N`: prefix
  [1.50736342357894e−5,1.50736342358962e−5].
- NO active-v, `6 18 v 18 0N`: prefix
  [0.0001100807837157324,0.0001100807837166725].
  Combined ON/NO full signed interval after their two L6 coherent tails:
  [0.0001052546572419703,0.0001450541786621200].
- OP active-u, `6 18 u 18 0p`: prefix
  [1.44911078679477e−6,1.44911078704358e−6].
  Its full signed orientation lies between −1.12777405168023e−6
  and 4.02599562551858e−6; active-v still pending.
- PN active-u, `8 18 u 18 pN`: prefix
  [0.0000961429446236954,0.0000961429450296786].
  Its full signed orientation lies between 7.1585403673513e−6
  and 0.0001851273492860226; active-v still pending.

After prior covered regions and NxN, both whole same-focus lower
budgets, ON/NO, OP active-u and PN active-u, the current rigorous
partial lower sum exceeds +0.0009232. It is NOT a lower bound on the
whole entry until including the two remaining adjacent active-v
physical labelings (PO and NP).

OP/PO now both completed at L6. Active physical v prefix
[8.20100064135438e−6,8.20100065131598e−6], with coherent angular omission
<=4.4662607429120e−6, gives full oriented [3.73473989844237e−6,1.26672613942280e−5].
Together with active-u this yields **[2.60696584676213e−6,1.66932570197466e−5]**
for the complete OP/PO pair; strictly positive. The corrected jointly
conservative ON/NO upper endpoint is 0.0001450541786621200. Only PN/NP's
active physical-v orientation remains as a prerequisite to the complete
global budget (its u orientation is already bounded above).

## Completed global sign (01:21 UTC)

The last adjacent physical-v marker+unfocused orientation completed
all six active radial panels with guarded L8 finite prefix

  [0.0001509143541944240, 0.0001509143543199573].

Its coherent angular omission is at most 9.4720736761220e−5.
Together with the completed active-u orientation this yields the
full paired PN/NP net

  [0.0000633521578005553, 0.0004307624403672001].

This exhausts all nine masked geometric classes. Their signed enclosure
ledger (grouping each pair of physical labelings without recomputing
or assuming symmetry) is:

| Class | Lower | Upper |
|---|---:|---:|
| OO, kernel-free absolute | −0.000228262534898237 | 0.000228262534898237 |
| PP, kernel-free absolute | −0.000494971452936927 | 0.000494971452936927 |
| NN, rank-weighted L10 angular guard | 0.0002464161054543795 | 0.0011072428463529485 |
| ON+NO, L6 | 0.0001052546572419703 | 0.0001450541786621200 |
| OP+PO, L6 | 0.0000026069658467621 | 0.0000166932570197467 |
| PN+NP, L8 | 0.0000633521578005553 | 0.0004307624403672001 |

All but the two same-focus grouped classes have strictly positive net
intervals. The total potential negative budget on the six grouped class
integrals is at most **0.000723233987835164**. This is a class-net budget,
not an upper bound on preprojection pointwise negative occupation.
It is already strictly smaller than the verified positive covered
subtotal lower 0.00128882838. Adding all lower and upper endpoints
respectively gives the normalized entry-10 signed interval

  **[0.0009832242785085036, 0.004616543420237180]**.

In particular its sign is strictly positive. This bound does not assert a
closed form or a high-precision value, and no independent exploratory
QMC value is used in the interval. The normalized holomorphic–topological integral
and its coefficient orientation are those in the pinned entry-10
reduction; do not infer a universal sign for arbitrary Feynman graphs.

### Cold verification and scope

1. Previous disjoint covered subtotal, including across-2 and [2,8]^2:
   verify the completed sector ledger at
   ht-contact-entry10-compact-regular-disjoint-atlas-2026-12-21.md.
   Its exact decimally rounded interval is [0.00128882838,0.00219355671].
2. OO and PP entire absolute bounds: the kernel-free coherent norm
   checker ht-contact-entry10-compact-below2-same-focus-kernel-free-budget-2026-12-21.py,
   arguments `0 8 16` and `p 8 16`.
   The separate same-focus signed prototype and angular tail are not
   added, because these entire kernel-free intervals already cover OO/PP.
3. NN finite prefixes: coarse guarded checker
   ht-contact-entry10-compact-below2-unfocused-NxN-coarse-guarded-prefix-2026-12-21.py
   arguments `10 22 u/v 18 NxN 0`.
   Use angular L10 line from
   ht-contact-entry10-compact-below2-unfocused-rank-weighted-tail-2026-12-21.py,
   arguments `4 12`.
4. All six adjacent finite prefixes:
   ht-contact-entry10-compact-below2-adjacent-classes-guarded-prefix-2026-12-21.py
   arguments `6 18 u/v 18 0N`, `6 18 u/v 18 0p`,
   and `8 18 u/v 18 pN`.
   Their angular tails are the corresponding L6/L8 lines in
   ht-contact-entry10-compact-below2-adjacent-coherent-tail-2026-12-21.py,
   arguments `0N 4 12`, `0p 4 12`, `pN 4 12`.
   Active label in these scripts is the smaller radius about the chosen
   focus. For translated marker classes use the existing checked signed
   change of source variables; no label interchange is assumed.
5. Recombine exact decimal interval bounds by
   ht-contact-entry10-final-global-sign-ledger-2026-12-21.py arguments
   `0.0001509143541944240 0.0001509143543199573`.
   The arithmetic uses exact Fraction and confirms the independently
   verified positive covered lower exceeds the signed class negative
   budget, as well as the sharper final interval above.
   No true collision tube, narrower partial square, or exploratory result
   is included as another contribution.

This is a rigorous sign result despite the remaining useful opportunity to
tighten individual intervals. In particular the long same-marker signed
prototype was started once and may later replace (not augment) its complete
kernel-free budget; the proof does not wait for it.