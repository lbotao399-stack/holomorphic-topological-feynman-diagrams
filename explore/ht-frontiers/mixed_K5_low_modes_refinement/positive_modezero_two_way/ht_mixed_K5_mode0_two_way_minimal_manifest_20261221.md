# Fixed mixed K5 positive modezero: minimal two-way replay and endpoint proof

All code below runs under Python 3 standard library with no executable
toolchain, network, attached archive data, or weights from B64/theta16.
Keep these five files in one directory, preserving exact basenames:

1. ht_mixed_K5_half_nodefree_elliptic_dual_series_20261221.py
   954e30134671b4282cab3d1e2ce538579ded5669891249abd9f3b41ce610f25b
2. ht_mixed_K5_half_geodesic_cap_high_order_fixture_20261221.py
   77237a7c0a88a67fa865d379ad0ac3fa14fd01bed18d6fe8fedd6404c12fc1ba
3. ht_mixed_K5_mode0_exact_longitudinal_tail_fixture_20261221.py
   cb1584f2053bb60131202b7302634790d628fd8454ee1147cdb26f16a793d357
4. ht_mixed_K5_mode0_archived_psi_second_geometry_20261221.py
   fee6619b39d77639e58cbe33334684073abba0f8ff2be14b4d7be3bb68011b38
5. ht_mixed_K5_psi_slice_two_way_secant_Holder_20261221.py
   6bcbf5eea608776c28d2f6de794325e3e14886e7c533375f0ffd0a93b60fb11e

Ordered replays (items 1–3 are imported automatically):
    python3 ht_mixed_K5_mode0_archived_psi_second_geometry_20261221.py
    python3 ht_mixed_K5_psi_slice_two_way_secant_Holder_20261221.py

The first gives matching intervals by two geometrically independent
orders, t-series and direct Fermi rectangle cover, at the exact same
asymmetric retained pair and both signs of the longitudinal window.
For the positive longitudinal sign the tight true series is
 [.0019293610230116500854,.0019293978143701947149].
The second splits only the same positive signed-longitudinal support
at theta=0 and brackets the genuine I by
 [.0019072836067489329639,.0019351213940912699756],
from separate moment bounds and positive secant/Hölder. This bracket
uses no direct product moment verification to compute either of
its two endpoints; the direct integral only cross-checks it. The
standalone finite fixture includes K_xy=(pi/4)e^(−h_xy) but does not
include x,y measure or physical external 128sqrt(pi).

Proof files for the independent signed replay:
- ht_mixed_K5_mode0_archived_psi_second_geometry_20261221.md
  3d321203b5c76a21aea3a232dd04ea16faf481cbb5eb98128586c2ed4a961b71
- ht_mixed_K5_psi_slice_two_way_secant_Holder_20261221.md
  c5a596c966f51f04504bdf9613555fba6dbc421a641642e328e63e4f536c7d87

Proof files for quantitative convergence (no full computation):
- ht_mixed_K5_true_lower_secants_separated_adaptive_20261221.md
  d11a3e2bf7cccd5173d5f32b8e87906322bafa009ed49430cf042d20f4cb406e
- ht_mixed_K5_secant_Holder_whole_mode0_endpoint_tail_20261221.md
  4fa27fe5d913c4f48c2eb7e8425ddfc1a99df0215adf0d9c82062c4ba0f6b2a6
- ht_mixed_K5_secant_graded_Fermi_site_count_20261221.md
  1e3e5801753c0455f6535ce8d5f018bf427b95375e2b071d1b5ee951c80de9ef

The endpoint note gives exact signed Fermi ideal tails and compact
contact-safe convergence; the graded count note gives its cell
construction. The final epsilon allocation appears in the two-way
proof: boundary defect delta~eps; retained metric widths ~eps;
spare metric width ~sqrt(eps) because its exact secant-Hölder
error is quadratic. Combined conservative geometry-cell count
is O(eps^-8); weighted directed moment errors are separately
budgeted O(eps). This does not bound arithmetic bit cost,
requested machine runtime, or the cost of any frozen archive.

Scope: canonical 2244343341, fixed real positive projected variable
mode zero (ordinary xy/xu, half yu), full compact-to-boundary limit
only as a proved architecture. No numeric full integral in this
package; no new fixed-period endpoint, complex deformation, analytic
base or other spectral modes; no generalization to signed source
words or arbitrary HT graphs. Distinct archive endpoint
replacements and partial B64 clusters are not dependencies.
