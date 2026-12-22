# Normalized signed transpose resolves the derivative at width 25/16

For the complete Gaussian DN profile the independent cold replay gives I′(16/25) in (0.00239890,0.00528908), and consequently −0.002167 < F′(25/16) < −0.0009825. Together with the previously certified positive F′(5/3) this places a strict local minimum in (25/16,5/3); it does not prove uniqueness or locate it inside the separate curvature collar. Unnormalized prior calculations were unresolved and not used as sign evidence.

## Noncancelling normalized radial kernel moments

For radius cell [a,b], width h, exact midpoint c, K=K4(z,r), let m be represented midpoint (|m−c|≤b 2^-52). Ordinary ∫(r−m)K dr is a subtraction of much larger primitives; instead set U=K0/h and V=a K1/h³. Integration by parts at c gives
 K1(c)=∫[h²/8−(r−c)²/2] K'(r) dr.
The positive bracket integrates to h³/12, its centered quadratic moment is h^5/240, and its first moment is zero. Thus
 U=K(c)+e0, |e0|≤h² max|K''|/24;
 V=aK'(c)/12+e1, |e1|≤a h² max|K'''|/480 + a·b·2^-52/h²,
where the last term uses the exact relation K1(m)=K1(c)+(c−m)K0 and K0≤h. For u=r²/(z+r²), rK'=-8uK, r²K''=(80u²−8u)K, r³K'''=(240u²−960u³)K. Compute all remainder bounds by interval evaluation in dimensionless u and h/a before tiny radius prefactors. Binary midpoint rounding in K(c) and K'(c) escapes no interval: its scaled effect bounded by (b/a)·2^-52 times 8 or72 respectively, below ordinary final directed pads. Overlap with true U from exact prior atan formula divided by h; this is essential in moderate cells where the exact positive mass is narrower than Taylor. V never subtracts naïve radial primitives.

One 30-cell kernel-only pilot included very first high-condition r=1/4096. At z=1 old aK1/h³ box width 1492.08 versus 2.4073e−10, z=16 old 35971.92 versus 2.4073e−10, proving the exact source of former artificial width in these cells. Normalized K0 can also improve early cells but not every radius, hence the intersection. The kernel-only script adjacent was run once, no physical inference.

## Rescaled finite Simpson transpose

Each positive source Simpson weight is exact rational and each M≥0 by its certified nonnegative spectral kernel; M_t remains signed. Accumulate W=Σ w M_t U, W_A=Σ w M U, V_s=Σ w M_t V and V_A=Σ w M V with dimensionless U,V. Use *bounded* slopes a A_r, a A_tr and curvatures sup |r² A_rr|, sup |r² A_trr|. Then the radial contribution is
 h{W A+W_A A_t+(h/a)²[V_s(a A_r)+V_A(a A_tr)]}.
External h (h/a)² goes on after forming dimensionless sums and boxes; absolute outward machine guards therefore cannot turn tiny K1 into Order(1) fake slope charge. The same normalization rescales the small-head weights (head radius multiplied once at end).

For weighted curvature remainders, B=Σ w |M_t|U, P(r)=Σ w M_t K. Then W=∫P/h and h sup|P'|≤8(h/a)σ B with σ=(b/a)^8. Thus mean-centered sign guard |W|_lower > h·sup|P'|/2. Compare guarded ∫ |P|(r−m)² /(h³) upper bounds σ B q0 and [|W|_upper + h·sup|P'|/2]q0, where q0=1/12+(b·2^-52/h)². If sign constant also use |W|_upper (1/2+b·2^-52/h)². The positive M counterpart is ≤σ W_A q0. Multiply by one half the corresponding scaled curvature and by h(h/a)². These are rigorous reweighted approximations; none of them assigns a sign to M_t. Source, tail and quadrature proof .00076 for t=.64 unchanged.


## Analytic pad and replay

## Analytic pad .00076 at t=.64

Constants: a=1+t²=881/625, q=2t/a=800/881. Original |U|≤16/3 and |z^k∂_z^k U_t|<37 K_k, K=(1,4,12,36,144). Original ray proof is same as t=.6: Gaussian cap C_D/2 ∑[3/t+2/(e |u|)] and primitive cap (5/4)[π∑1/|u| +3√π/t], with u widths .36,1.64, both together <37. Use exact rational π<22/7, √π<9/5, 1/e<3/8 where needed.

* **z Simpson**: same gamma polynomial P(n)=552+1476(n+1)+741(n+1)^2. Sum cA_j q^n/a times (16/3)[(n/t)P(n)+(n+1)q P(n+1)]+37P(n) over n=2j, cA_0=1,cA_j≤.3. Exact geometric summation gives <92,695,388. Source cell h/z≤1/135 (2·135^96<136^96), Peano maximum h^4/1152 gives error <.000243.
* **Radius head**: uniform fixed-angle proof of |A−A0|≤48r+160r² and |A_t−A0'|≤1700r+8800r² remains valid. For b=1/4096 use integrated positive nodal mass bounds <1.709773 and <29.728418 for M and the positive derivative surrogate W, plus <.0001 Peano corrections each (using previous source derivative sum with U=1). Radius head error <.000130. The r>24 derivative tail e^−(1−t)^2y times polynomial is negligible by direct angle-ray bounds.
* **Omitted counts**: under exact μ normalized by q^n/a, Y=az is Gamma(n+1,1), score γn+q(n−Y) with γ=(1−t²)/(t a)<.655. For n≥102, RMS sqrt(n+2)≤n/10, giving E|score|<.82n. For j≥51 cA_j<.91/357, so geometric sum bound q^n/a [(16/3)·.82n+37] gives <.000289.
* **Late z**: α=(1−t)^2=.1296. Split n≥λ/2 where λ=2tz and cA_j≤.91(.32z)^−3/2<.006 for z≥96. For Poisson N of mean λ, E|N/t−2tz|≤sqrt(2z/t+4(1−t)²z²)<.8z on this late range. Bound contribution by .006[(16/3)·.8z+37]e^−αz. The complementary counts n<λ/2 obey Poisson Chernoff probability ≤e^−λ/8 and score magnitude ≤1.28z, giving [(16/3)·1.28z+37]e^−(α+.16)z. Their total integral <.000088 by elementary two exponential moments.
* **Early z**: z≤2^-16, M≤3√z+2z², |M_t|≤4z^1.5+6z²; ∫[(16/3)|M_t|+37M]<.000005.

Total of displayed analytic bounds .000755<.00076. Source table interpolation, h-moment source approximation and all angular/radial numerical nodal uncertainties remain enclosed *inside* computed interval, not replaced by the analytic pad. No physical sign or bracket from this staged file yet.


Run `node export_native_bank_for_medium_block.cjs > bank.json` then `node check_right_derivative_25over16_normalized.cjs bank.json "$PWD/certified_scalar_source_table.cjs" full`. Independent exact total analytic pad audit: `node check_right_derivative_25over16_pad.cjs`.

```json
{"mode":"full","rMS":16597,"zMS":53411,"nd":4339,"radialPanels":598,"angleMax":0.005108510271731468,"radMax":0.06728966785290834,"diag":{"oldAngular":0.000122339977580363,"newAngular":0.00011835185160711896,"slope":0.00006307257460936974,"oldRad":0.0013143754335441995,"newRad":0.0005015400011227289,"coefficient":0.0000018207771041199127,"signedKernel":0.7965636245606409,"absKernel":0.9055365219005729,"signPanels":598,"absDominates":0,"worst":[[0.8091305751159616,1.7851538195415176e-7,1.764173674604901e-7,0.000009232074559277493,0.000003488103628796474],[0.824860594335302,1.6535397864842896e-7,1.634789547915766e-7,0.000009263848214604632,0.0000035005219154190486],[0.7937005259840995,1.9257331740291062e-7,1.902251415796104e-7,0.00000918349699172113,0.000003469411277210431],[0.8408964152537145,1.530231201456326e-7,1.513491660377599e-7,0.000009277916555043237,0.0000035063167058868347],[0.778564726536447,2.0750664819203383e-7,2.0488246000106196e-7,0.000009119418566332565,0.0000034449408572994424],[0.8572439828530733,1.4147932610605097e-7,1.3998639968496602e-7,0.000009273296229742415,0.0000035051102078997044]]},"preOmissions":[0.003158910259163019,0.004529067142463334],"final":[0.0023989102390572377,0.005289067162569116],"strict":"I_POS","elapsed":72554,"scalarMS":1089,"sourcePrepMS":1455}
```
