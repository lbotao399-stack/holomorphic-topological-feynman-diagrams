# Repaired direct 8-panel fixed Gaussian curvature, simple minimum and dilation branch

Physical scope: actual compensated Gaussian at a=−1, normalized right-width F(w)=w² A(w) in the same normalization as the immutable endpoint-gradient certificates. Set a=25/16, b=500/313, Δ=175/40064. All eight corrected panels passed independent cold replays, not a surrogate patch. On [a,b], .00731 < F″(w) < .208478. There is exactly one stationary point in [a,b], a simple strict minimum w_*∈(502305/320512,31825/20032)≈(1.567195612021,1.588708067093). No claim about other widths, other Gaussian normalizations, global right uniqueness, or any saddle source.

## Repaired exact replay artifacts
Numerical proof uses corrected panelized checker `joint_width_hessian_repaired.cjs`; SHA256 exact bytes 164941b6b5f74b58fa429ab166f0a258697622ae7dc8208bedbecc2c91707dbd. Native Bank exact bytes 237886, SHA256 bb7209a059a69b8d6fe5302e5eeb6b388d57c68046be5c28d5d658d654e2ef37 (authenticated generation from native Bernstein exporter, not a user raw dataset). Execute each k=0…7 separately: ulimit -c 0; JOINT_CAP_MS=235000 timeout -k 1s 240s node --max-old-space-size=192 --max-semi-space-size=4 CODE BANK k. All eight independent runs EXIT0. Raw notes ht-dn-right-joint-width-hessian-Wk-REPAIRED-raw-receipt.md (replace k) include all bins and parity receipts. Earlier pre-repair width results are withdrawn and not used here.

Panel W_k=[a+kΔ,a+(k+1)Δ], every shared endpoint is the same exact rational. Retained v≤576, n≤100 (even) curvature enclosures, outward exact decimal rounding:
- k=0 [.02796028366400,.19723947254476], 118.050s.
- k=1 [.02563308643290,.19345318601646], 147.285s.
- k=2 [.02337409597940,.18977939517920], 87.258s.
- k=3 [.02117554305961,.18621098948041], 78.228s.
- k=4 [.01903327284090,.18275454531477], 105.269s.
- k=5 [.01693390782811,.17940992205633], 175.604s.
- k=6 [.01490565533676,.17614676038171], 123.146s.
- k=7 [.01292668032175,.17298375821524], 119.484s.

Each proof has 71 prescribed continuous fixed-v cells from 0 to576, centered exact source Beta moments and native Bernstein pin X moments, 106 earlier row identities and 404 independent higher k=3..6 rational row parities, 24 exact BigInt-overlap pin anchors, full primitive w=3 accumulation with the nonzero v=0 analytic guard and 96 signed analytic mixed primitive fixtures. Additional standalone order-three audit checks angular derivative 48 independent integer fixtures and exact source T3 polynomial coefficients for all 51 native modes. Required Gaussian geometry and source factoring, the joint width midpoint + signed integrated third derivative mean-value formula, repair normalization, and comparison of all-v and v-subset omissions are in [the corrected first-panel study](JOINT_WIDTH_FIRST_PANEL_REPAIRED_CURVATURE.md) and the older analytic omission sections preserved after erratum.

## Whole physical v/mode closure
Fixed-b and b-free Beta representations agree modewise before derivatives, on the entire v-integral. Thus absolute omitted-mode tail for the *whole* physical integral is <.00561 by exact matched signed normalization (active + constant boundary). Sharper proof via actual c_A,j Catalan moments gives <.004510761702; see ht-dn-right-joint-width-sharp-whole-mode-omission.md and its code. These numbers do not apply to arbitrary restricted subbands. Every retained terminal v≥576 contribution is positive by uniform analytic proof [the exact positive terminal certificate](FULL_PHYSICAL_CURVATURE_POSITIVE_TERMINAL_V576.md); every mode terminal is also positive and their total ≤.006726862376 via exact asymptotic/rational envelope in ht-dn-right-joint-width-W0-tail-and-gradient.md. Consequently full physical lower uses finite retained lower minus .00561 (no need to numerically add positive terminal), and full upper uses finite retained upper + .004510761702 + .006726862376. This gives the stated conservative uniform lower and upper by the exact rational join ledger.

## Endpoint slopes and narrower root bracket
Independent immutable pinned endpoint derivatives on dn_fixed_source_dilation at commit ae7c93be88b76bd0be537e5c58f513ba2bb79e29: FULL_RIGHT_DERIVATIVE_25OVER16_NORMALIZED_TRANSPOSE.md gives −.002167<F′(a)<−.0009825; FULL_RIGHT_MINIMUM_25OVER16_TO_500OVER313.md gives .00163053<F′(b)<.00250767. Strict curvature and continuity give exactly one simple stationary within [a,b]. Use refined full physical upper U_k=upper_finite_k+.004510761702+.006726862376. At L=a+(1+3/40)Δ=502305/320512, F′(L)≤F′(a)+Δ(U_0+(3/40)U_1)<−15425696682177/3205120000000000000<0. At U=a+6Δ=31825/20032, F′(U)≥F′(b)−Δ(U_6+U_7)>235635790587/32051200000000000>0. Exact check `joint_width_eight_panel_gradient_join.cjs`, independent EXIT0.

## Dilation crossover
For 1<r≤1003/1000, use only finite width chart [a,b/r]. Exact a·1003/1000<L and U·1003/1000<b imply endpoint sign conditions of D_r(w)=(F(rw)−F(w))/((r−1)w)=∫_0^1 F′(w(1+(r−1)t))dt. Because F″>0 on full bracket, D_r strictly increases, giving exactly one interior zero there and a simple raw contrast crossing. Moreover w_*/r<w_r<w_*. Implicit differentiation at r=1 from C² gives w_r=w_*−(r−1)w_*/2+o(r−1). No conclusion about any crossover outside [a,b/r] or r above 1.003.

Independent finite runtime in seconds by panel: 123.524, 278.260, 265.049, 181.824, 143.132, 225.503, 118.344, 69.203. Each reproduced the indicated signed bounds. The same-bank hash and all corrected mixed derivative guards were checked.
