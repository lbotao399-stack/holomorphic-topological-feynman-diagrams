# Terminal finite minimum to t=.90: an exact change from rectangular to zero-manifold guards
Author angular, correlated tail and high-precision seam replays EXIT0.  Continues the same finite terminal strict minimum from .80 to .90 in eight exact .0125 temperature slabs. No connection to the joint-corner Watson fold and no all-phase root census beyond the earlier density regime is asserted.

## Exact obstruction to the old rectangular criteria
At t=.8875, z=.8809834, ξ=−8.2044916 (a corner of the last ratio/phase rectangle), two directed exact checks give C∈[.001035375,.001035376]>0 and J∈[2.5257,2.5258]·10^−8>0, even though this point is not a fold (H between −.000234443270 and −.000234443269). Here J=H_z Hξξ−Hξz Hξ; C is the signed left-tail coefficient bracket. Thus “C<0 and J<0 over the full parameter rectangle” genuinely fails and cannot be repaired merely by stronger rounding. This is not a degeneracy of the actual finite branch.

## Conditional-sign change of chart
H_z<0 and strict opposed H signs on z faces are still proved on every whole box, giving unique H=0 ratio graph. On first six slabs J<0 holds throughout as before. On highest two slabs take fixed λ near .12049,.11800; σ=−.01436,−.01385; let P=Hξξ−λHξ+σH and R_z=Hξz−λH_z (combine at polynomial coefficient level before interval bounding). Exact guard −H_zP+R_zHξ>0 is precisely −J−σH_zH>0. Restricted to H=0 this proves the required J<0, so on that graph derivative of Hξ in ξ is J/H_z>0. Corrections on phase faces are separate R=Hξ−λ_face H with independently chosen rational left and right λ; with H=0 this gives strictly opposite Hξ signs. Thus unique regular analytic strict minimum, since J/H_z=Hξξ>0 at H=Hξ=0. Each fixed-t seam contraction is required to match adjacent slabs and the previous .8 chart.

On all eight whole boxes a different correlated guard C+λ_tail H<−1/2000 is exact; λ_tail ranges from 9.83 to 10.51 as encoded. Sharp interval proof combines derivative cancellations in mean-value bound, using exact elliptic mean and q derivative. Consequently C<−1/2000 on true H=0 ratio graph and particularly at finite folds, even though unconditional C sign is false. This preserves positive left tail and strictly separates finite fold from a negative-infinity threshold; right tail negative via U3(1)<0 for finite boxes. Neither implies a full real census after the earlier exact loss of density monotonicity.

## Angular continuation exact replay
Takes pinned scaled_u.json and integer group 0..3. Exact high-q shifted kernels with polynomial expansions and analytic geometric tails (base q up to .886, cutoff 420) and denominator bounds valid on each chart. All four groups passed; group 3 via conditional J. Preliminary unconditional J run was inconclusive in interval arithmetic; subsequent directed point proof above verified actual positivity at off-graph corner.
See [`terminal_minimum_080_090_slabs.py`](terminal_minimum_080_090_slabs.py).

## Correlated tail exact replay
Same input and group. All EXIT0 on eight boxes and C+λ_tail H<−1/2000. Counts of leaves [1,2,2,2,4,10,16,32], max depth 5.
See [`terminal_minimum_080_090_tail_guard.py`](terminal_minimum_080_090_tail_guard.py).

## Seam contractions
Takes pinned scaled_u.json. Final outward denominator 2^128, rigorous angular cutoff 730, fixed-t cube radius 2^−47 after exact midpoint Newton recentering. Outer rectangle containment checks for both adjacent slabs and old .80 chart. At q≈.891 the former 96-bit / larger-radius contraction became inconclusive; that is not taken as a physical failure. Exact final receipt appended separately.
See [`terminal_minimum_080_090_seams.py`](terminal_minimum_080_090_seams.py).

## Exact off-graph rectangle witnesses
Tail C proof, no source input:
See [`terminal_minimum_080_090_C_corner.py`](terminal_minimum_080_090_C_corner.py).
Derivative J proof, takes pinned scaled_u.json:
See [`terminal_minimum_080_090_J_corner.py`](terminal_minimum_080_090_J_corner.py).

## Exact seam completion and endpoint scope
Author EXIT0 all nine fixed-t contractions. Last norm ceiling×10^9 297163331, center residual ceiling×10^18 8, with phase interval×10^10 [−80989342657,−80989342656], ratio [8803334405,8803334406]. The high precision step certifies the actual overlap with t=.8 old arm; all 8 continuation slabs are complete. Signed negative-side coefficient A=−(1−k)^2(1+z)W C/π>1/4000 holds on the verified fold because C<−1/2000 there, W≥π, k≤9/19, z≥.8260407. At .9 physical corner ratio η=(1−2k)/(1−z) lies in (.43981860,.43981861), far from a proved η→1/6 matching scale; the endpoint is not claimed to already belong to the Watson corner tube. The old unconditioned rectangle obstruction is resolved by correlated inequalities only, not by asserting sign everywhere in ambient chart.

## Reproduce independently

Use the same pinned scaled_u.json as [the t=.80 certificate](TERMINAL_MINIMUM_THROUGH_T_0_80.md). Run `python terminal_minimum_080_090_slabs.py scaled_u.json GROUP` and `python terminal_minimum_080_090_tail_guard.py scaled_u.json GROUP` for GROUP 0–3. The seam and J-corner checker also take scaled_u.json, and the C-corner checker takes no arguments. All eleven independent exact cold jobs passed; the recorded C and J corner signs are strictly positive off the fold and do not violate the correlated estimates on H=0.
