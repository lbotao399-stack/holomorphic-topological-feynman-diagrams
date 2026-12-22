# Physical right minimum between 25/16 and 500/313

For the complete fixed compensated Gaussian DN profile, independent exact replay gives 0.00163053 < F′(500/313) < 0.00250767. The [previous certificate](FULL_RIGHT_DERIVATIVE_25OVER16_NORMALIZED_TRANSPOSE.md) gives F′(25/16)<0, so at least one strict local minimum occurs in (25/16,500/313). This brackets existence, not uniqueness, simplicity, or placement in the separate small convex collar.

Source t score n/t−2tz for n=2j is ((250000j)z_den−97969 z_num)/(78250 z_den). Exact j≤50 and original scalar pin source evaluation reused. F' factor −97969/250000. t stays in proven radius-head region; x=(1+t²)z<144 at z≤96. Same original full z range, 96 cells/octave, r from 1/4096 to 24, same adaptive angular panel counts. This does not redo root's t=.64 normalized full replay.

Geometry uses the noncancelling normalized mass of [the normalized kernel moment proof](FULL_RIGHT_DERIVATIVE_25OVER16_NORMALIZED_TRANSPOSE.md) but **does not transpose** z sums. Let h=b−a, K0bar=(∫K)/h, K1bar=a(∫(r−m)K)/h³, where m is machine midpoint. Then each radial cell's integral is centered as
 h[K0bar A(m)+(h/a)² K1bar·(a A_r(m)) ± E K0bar],
 E=½ sup|r² A_rr|·(b/a)^8[(h/a)^2/12+(b·2^-52/a)^2].
This follows exact quadratic spread and noncancelling normalized first moment. Use exactly same for A_t. Propagate original source μ,μ' signed components by z Simpson, including C_D and analytic small-radius head for U and U_t. The proof bounds geometry per node and pointwise monotonic positive radius mass before applying signed sources; no absolute guard is applied to a bare tiny K1 followed by huge-slope multiplication.

Exact changed analytic omission/Peano pad total .0004296099716284 downward telemetry and strict <.00044 by exact rational audit. Terms:
* z Simpson <.000174476 using t-specific gamma derivatives and 96/oct, no approximation of source score.
* radius head discrepancy <.000119065 under 1/4096 analytic head, positive Simpson mass caps for M and M_t absolute surrogate and fixed-angle A_t bound from t=.6 proof; r>24 negligible.
* count j>50 <.000101510: exact integrated gamma score γn+q(n−Y), E|s|≤.82n for n≥102, q=2t/(1+t²), cA_j≤.91/357.
* z≥96 <.000030151 by n≥λ/2 cA_j≤.006, E|s|<.8z and e^-αz with α=.139876; n<λ/2 Chernoff exp(−λ/8), |s|≤1.252z.
* z≤2^-16 <.000004411, absorbed with head. Exact exp upper bounds in audit are rational reciprocals of finite positive Taylor lower sums. Source/scalar numerical boxes and angular/radial nodal errors are inside computed intervals, not assumed by this pad.


## Independent replay

Run `node export_native_bank_for_medium_block.cjs > bank.json`, then `node check_full_right_width_derivative_500over313.cjs bank.json "$PWD/certified_scalar_source_table.cjs"`. Check the rational ledger via `node check_right_500over313_derivative_pad.cjs`.

```json
{"rMS":14537,"zMS":52744,"radialPanels":598,"nd":4339,"angleMax":0.005413456165061982,"radMax":0.009661033785463418,"maxNodalWidth":0.0003075171944568189,"preOmissions":[-0.005959120617376195,-0.00460084475608369],"pad":0.00044,"final":[-0.006399120637504178,-0.004160844735955707],"Fprime":[0.0016305351716972257,0.002507661818992741],"strict":"I_NEG","scalarMS":892,"sourcePrepMS":1430,"anchors":60,"elapsed":69606}
```
