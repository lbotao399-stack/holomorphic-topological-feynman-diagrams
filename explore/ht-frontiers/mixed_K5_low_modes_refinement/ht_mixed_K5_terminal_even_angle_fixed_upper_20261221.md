# Same-mask fixed physical upper: terminal cap via symmetric angle

Canonical actual fixed real mixed K5 2244343341, ordinary xu/xy
and half yu. This changes only the old Fermi terminal upper cap
and uses no asymptotic estimate at the finite terminal height.
The lower endpoint and all other positive upper blocks are unchanged.

## Pinned source/support before replacing any ceiling

Use the published disjoint terminal support geometry in
mixed_K5_low_modes_refinement/
ht_mixed_K5_archive_terminal_exact_strip_band_20261221.md
(and its accompanying exact Python replay). The omitted
Fermi strips are covered by \(R_u<b=.00019175\) plus the
nonoverlapping band \(b\le R_u<a=.000255664,\ |\cos\phi|\le2/3\).
The verified positive band upper remains
.000000443803405614. No more favorable angular support
is assumed in the below-b charge, and no physical unknown
is subtracted. We replace the one exact upper addend
.000130583773755414 on the same support by a stricter upper.
The complete public previously accepted eight *other*
positive addends sum as in the pin; no private differences
are required for the new public-baseline total.

The underlying fixed-point arithmetic and five positive
regions are those of
mixed_K5_low_modes_refinement/
ht_mixed_K5_finite_spare_integer_replay_20261221.py,
SHA 375223870bc6a8f52dd7ae19047d360b813faee338c20366f0c889aad4ed4400.
The analytic physical estimates for those regions are
in the already published
mixed_K5_matched_spare_enclosure/
ht_mixed_K5_finite_spare_ideal_split_two_sided_proof_20261221.md.
Fine B input uses the separately accepted directed upper
.013575737059226562 from
mixed_K5_matched_spare_enclosure/
ht_mixed_K5_B_fine_radial_shift_receipt_20261221.md,
not a chart-restricted or rounded mean B as an upper.

## New main sector and optional annular improvement

Use the same retained cutoff \(\min R_{x,y}\ge\eta\)
and main spare cut \(|t|\le d\), \(t=\theta_u-\pi\).
Keep the existing upper near-anchor P0 and Lorentz P3
bounds \(P_0(u)\le c_0 r,\ P_3(u)\le
r/(r^2+\kappa t^2)\), and existing uniform positive
distance-ratio bounds \(e^{-h_{iu}}\le L r P_{\pi+t}(i)\).
Keep the angular upper \(J\le(\pi/4)/(1-(b/\eta)^2)\)
as proved for this exact full physical kernel; all are
from the pinned finite-spare proof. Factor exact retained
\(P_3(x)P_3(y)^{1/2}\) into B. Retain the exact angular
modulation coupled with the normalized P5 factor:
\[
 M(t)=
 \frac{(P_{\pi+t}(x)/P_3(x))(P_{\pi+t}(y)/P_3(y))^{1/2}}
      {1+\sqrt{1-r^2}\sin t}.
\]
It has \(M(0)=1\);
\[
 |(\log M)'|\le U=\frac3{2\eta}+\frac1{1-d},
 \quad |(\log M)''|\le V=\frac9{2\eta^2}
                     +\frac1{1-d}+\frac1{(1-d)^2}.
\]
For each Poisson angle log differentiate the denominator
\(D_\theta\): \(|D_\theta'|/D_\theta\le R_i^{-1}\),
\(|D_\theta''|/D_\theta\le2R_i^{-2}\). For the
remaining log factor use \(|1+\sqrt{1-r^2}\sin t|\ge1-d\)
and first and second derivatives in modulus at most one.
Thus \(|M''|\le M_2=e^{Ud}(U^2+V)\).
Average exact t with -t before differencing, giving
\(\{M(t)+M(-t)\}/2\le1+M_2 t^2/2\).
This is valid at every retained position, not just
angularly averaged site weights. The full-line
Lorentz second moment equals \(\pi r^2/(2\kappa^{3/2})\);
divide by mass \(\pi/(2\sqrt\kappa)\), then integrate in
r∈(0,b). The old upper tilt factor from the absolute-angle
linear secant can therefore be replaced by
\(1+M_2 b^2/(6\kappa)\) within the same positive main sector.

For the middle \(\ d<|t|\le\pi/3\) independently retain the
old balanced unweighted charge or take the smaller cap
using exact transfer inequality
\(F_x F_y\le2\sqrt2 r^{3/2}R_x^{-2}R_y^{-1}
(P_3/P_0)^{3/4}\). On this region \(P_3/P_0\le4/(k_a t^2)\)
by \(P_0\ge r/4\) and old \(P_3\le r/(k_a t^2)\).
Multiplying the previous angle density bound
\((2/\pi)c_a^{5/4}k_a^{-5/4}c_5 r^{3/2}|t|^{-5/2}\)
and the same weighted retained \(K_\eta^{(w)}\) gives a
finite weighted alternative; integrate r³ to \(b^4/4\)
and both tails \(|t|^{-4}\) to \(2/(3d^3)\).
Selecting the smaller *outward* cap is valid;
no subtraction from another sector or assumption on its
mass is used. The remaining low retained, flank and
opposite hemisphere upper pieces are unchanged.

## Exact fixed replay and scoped endpoint totals

New standard-library fixed-point script
ht_mixed_K5_terminal_even_angle_replay_20261221.py
Place beside the pinned old integer parent and run
python3 on the new replay with args 14 31
(\(\eta=.014,d=.031\)); EXIT0. Optional argument scan
only chooses among separate valid finite upper bounds,
not used in this published claim. The five outward
printed physical caps for below-b are
.000004912711818071, .000116838070174629,
.000000713742653204, .000000206202188846,
.000003337420962569. Sum outward before final decimal:
.000126008147797317. Add existing positive band to get
the same-support terminal upper
\[
                       .000126451951202931 .
\]
Directed terminal improvement .000004131822552483.

**Public-baseline composition (safe without private blocks):**
replace its terminal addend in the previously exact
20.124130058782959094 total:
\[
 20.124130058782959094 - .000130583773755414
       +.000126451951202931
   =20.124125926960406611 .
\]
Hence \(P+Q<20.124125926960407\) on the public baseline.

No fixed lower endpoint or alternative support is affected.
