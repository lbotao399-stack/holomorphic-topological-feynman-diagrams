# Terminal strict minimum connected to t=.6; exact separation from infinity line
All three angular groups and the seam, tail, and density obstruction checkers passed separate cold replay. The *distinct terminal minimum* from the low-temperature three-fold atlas continues as one analytic nondegenerate finite fold on every t∈[.11,.60]. At .60, −5.7894176506<ξ<−5.7894176505 and .7605458311<z<.7605458312. The exact normalized negative-tail coefficient bracket C<−1/50 strictly throughout all ten enclosing parameter boxes, hence no finite-fold/interruption-at-infinity collision here, even after z exceeds the previous outer-line range z≤2/3. No asserted global upper-temperature continuation or identification with the late joint-corner Watson fold. The two inner cusp arms are not part of this argument.

## Exact finite continuation and separation
At each fixed k, H is strictly decreasing in z (H_z<0) with opposite z-face signs. Thus H=0 gives unique z=f(ξ,k). Its Hξ derivative along ratio graph is J/H_z>0, where J=H_z Hξξ−Hξz Hξ<0 by exact checks on full boxes. On phase faces R=Hξ−λH has strict opposite signs and equals Hξ on zero graph. Therefore a unique analytic strict phase minimum satisfies H=Hξ=0 for each temperature in slab, and at fold Hξξ=J/H_z>0. At every shared t face, an independent tiny fixed-k two-variable contraction in (ξ,z) lies strictly in both slabs; same at t=.11 into low-band terminal chart, identifying the actual prior branch. Numeric seeds are only recentered by exact interval midpoint Newton; all seam claims use final contraction norm.

The same exact angular tail identity A=−(1−k)²(1+z)W C/π holds wherever q<1, including z>.666. W≥π; k≤3/8 and z≥.649618. Our C margin implies A>.0128 uniformly, so left tail positive and uniformly separated from zero on this continuation. It is a distinct finite fold from any actual negative tail discriminant, not merely separate ratio markers. Far-right sign negative from U3(1)<0 uniformly (t≤.6, z<1). These two signs and local shape guarantee an additional real root to the right of each minimum, but do not alone count the entire real set.

## Real obstruction to the older monotone-density argument
Earlier first slab .11≤t≤.15 has positive Z by splitting x in four exact Bernstein quarters; later slabs' natural Bernstein bounds are not used as evidence of sign. At t=.6, with x=.49 and the entire exact fold z bracket above, directed Bernstein proves normalized Z<−.14, so physical D′>0 since the pinned denominator is negative. In particular along the certified connected arc the derivative at x=.49 changes sign. This is a genuine obstruction to applying the previous whole-phase at-most-three proof verbatim, not evidence of a new fold or tail transition. Do not claim full-real root census in the later terminal boxes without new sign-variation work.

## Angular continuation replay (integer argument group 0,1,2)
Pinned scaled_u.json. Shifted angular moments/phase Taylor with outward integer operations. Exact first/second/third groups EXIT0. Strict −J margin ≥58890086088573375998366/2^96 on all boxes; strict ratio derivative magnitude ≥16479497166790044575384541971/2^96. R combined at coefficient stage. Human outputs name each slab and guard, all audited.
See [`terminal_minimum_slabs.py`](terminal_minimum_slabs.py).

## Seam replay
Pinned scaled_u.json. All eleven exact contraction cubes r=2^−40 EXIT0; largest contraction norm <.001288; largest adjusted center residual <1.16e−13. Explicit two-chart/low-band containment assertions. Output last phase×10^10 [-57894176506,−57894176505], ratio×10^10 [7605458311,7605458312].
See [`terminal_minimum_seams.py`](terminal_minimum_seams.py).

## Separation margin replay
No external input; exact complete elliptic mean by Wallis rational series, outward dyadic subdivision. All ten boxes PASS C<−1/50. Worst directed C upper×10^9 is −20005284; subdivision leaves 1,2,4,5,13,20,45,88,229,742 per temperature slab.
See [`terminal_minimum_tail_guard.py`](terminal_minimum_tail_guard.py).

## Exact density obstruction replay
Takes pinned d4_finite_high_tilted.py. Output strict upper below −7/50 on x=.49 and endpoint seam z bracket, and EXIT0.
See [`terminal_minimum_density_obstruction.py`](terminal_minimum_density_obstruction.py).

### Reproduce
Use the [pinned angular polynomial](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/c3bc9761359b736c4e93f2a3f1509096dec08d74/certificates/ht-four-terminal-global-to-seven-tenths/inputs/scaled_u.json) and [pinned symbolic density prefix](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/c3bc9761359b736c4e93f2a3f1509096dec08d74/certificates/ht-four-terminal-global-to-seven-tenths/workers/d4_finite_high_tilted.py). Each script uses Python 3's standard library. Run `python terminal_minimum_slabs.py scaled_u.json GROUP` for GROUP=0,1,2, `python terminal_minimum_seams.py scaled_u.json`, `python terminal_minimum_tail_guard.py`, and `python terminal_minimum_density_obstruction.py d4_finite_high_tilted.py`.
