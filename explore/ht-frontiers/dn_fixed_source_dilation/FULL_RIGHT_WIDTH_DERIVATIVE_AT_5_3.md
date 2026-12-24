# Directed full physical derivative at w = 5/3

For the fixed compensated Gaussian physical normalization in [the preceding whole-profile contrast](FULL_RIGHT_WIDTH_CONTRAST_AND_NARROWER_MINIMUM.md), write I(t)=F(1/t). Exact directed replay with all omitted domains charged proves

-0.023601 < I'(3/5) < -0.017254; in physical width, 0.0062115 < F'(5/3) < 0.0084962.

Together with F(16/11)<F(1.00034) and 16/11<5/3, the positive right-end derivative excludes that endpoint too. Analyticity and nonconstancy give at least one strict local minimum in (1.00034,5/3). No claim of uniqueness, simplicity, or a global stationary-point count follows.

## Directed program

Use exact j≤50 source and table architecture from the cold full value replay; at rational z use ∂t μ_n=(n/t−2tz)μ_n, with exact signed rational score (50 j d−18 z_num)/(15 d) at n=2j, t=3/5. Apply the signed weights to shared positive R_j. The physical readout I'=∫(M_t U+M U_t), with C_D correctly included only in U. One t-dual over a 2-jet in r or s computes ∂t and all required mixed derivatives; no differentiation of prior interval error or of a sampled profile. For angular point at fixed r, s jet uses (value,h derivative,h² second derivative) and midpoint remainder h/24 times the curvature upper bound. For radial cell, r jet uses (value,r derivative,r² second derivative); this gives both center first derivative bounds and Taylor second remainder for A and A_t. Shared exact K0/K1 radial moments and true original primitive elimination as in previous physical code. The angle coordinate x is evaluated algebraically as sqrt(K)·u/sqrt(1+u²), u=s/(2tr), in both t-duals, not finite-differenced. The code assembles all retained modes with outward arithmetic. The independent hosted run finished successfully with the full retained domain and the analytic padding below.

## Proved absolute analytic pad .00098 on I'(3/5)

### U_t and source Simpson
In the original angular (θ,y) representation before integration by parts, D=d+t²y, u=σ−t, m=t+uθ, v=m sqrt(y/D). Then h=y^−1/2Φ(v), G=D^−1/2 e^−v², |v_t|≤1/t+|v|/t. Consequently |h_t|≤(3/(2t))y^−1/2 using |v|e^−v²≤1/2, and |G_t|≤3 d^−1/2/t using v² e^−v²≤1/e. Include the derivative of e^−u²y: its pointwise bound is 2/(e|u|) for Gaussian, and primitive y integration gives π/|u|+(3√π)/(2t) per ray, before multiplying ∫Fθ³=5/4; Gaussian mass per ray is C_D/2. Thus ∫ absolute differentiated contributions <34 at t=3/5, and |z^l ∂z^l U_t|≤34 K_l, K_l=(1,4,12,36,144), since K4/K_D are independent t. The original-positive-kernel |z^l U^(l)|≤(16/3)K_l remains valid.
Retain q=2t/(1+t²)=15/17, a=34/25. Set P(n)=552+1476(n+1)+741(n+1)² from exact gamma curvature estimates in the earlier Peano proof. Also ∂t μ_n=(n/t)μ_n−(n+1)μ_(n+1), so apply the gamma absolute bound to both term types. Bound ∫|z⁴∂z⁴I'_density| by the geometric sum over even n=2j of
 cA_j/a · { (16/3)[(n/t)q^n P(n)+(n+1)q^(n+1)P(n+1)] +34q^n P(n) }.
Use cA_0=1,cA_j≤3/10. Every sum is exact rational; for the polynomial in j use its binomial difference coefficients and Σ binom(j,k)p^j = p^k/(1−p)^(k+1), p=q². Total <37,123,366, giving source Peano <.000492 using h/z0≤1/90 and pointwise Peano kernel factor h⁴/1152. Peano applies to exact original full-radius integrand, retained j; node radius replacements are charged separately.

### Radius head
Active r=0 value A(t,0) is the one proved previously; differentiating its *explicit expression* yields A'_0=−[exp(−1)+81exp(−1/t²)+2Φ(1)]/32, after cancellation of Φ(1/t) derivative with derivative of t exp(−1/t²). No derivative of an O(r) remainder is inferred. Exact shared coordinate derivatives give x_t=x(A−B)/t with A=e/(1/4+e),B=4e/(s²+4e). Thus ∫|x_t|ds≤2r sqrt(K) through ∫ s/(s²+4e)^(3/2)ds. Angular displacement remains ∫(.5−x)ds≤tr.
For the differentiated residual, put J(θ)=θ²/t²+(1−θ)², R=ρJ, R0=s²J, V=2tyρ, A*=(1+t²)y+R, D=A*−V, S=(1−e^−2V)/2, Z=t(A*−1/2), W=Z−(Z+1+tV)S. Compare at fixed θ to y=0. Uniform for .55≤t≤.6875 and y≤1/4096: ρ−s²≤2y, |ρ_t|≤6y, |R_t−R0_t|≤46y, |A*_t−R0_t|≤48y, 0≤D−R0≤9y, |D_t−R0_t|≤51y, |S_t|≤3y. Also |W−Z0|≤12y, |W_t−Z0_t|<74y, |W|≤3, |R0_t|≤13, |Z0_t−R0_t Z0|≤38. Thus |∂t(e^−D W)−∂t(e^−R0 Z0)|<730y. Multiply Fθ⁴/(4K) with its own t derivative (|∂t(1/(4K))|≤6y) and fixed-angle deviation ≤2y, giving ≤4300y each ray. Primitive scalar derivative deviation ≤150y by |g(u,y)−u|≤5y and |∂u g(u,y)−1|≤9y for g=u e^−u²y, u≤1.7.
For the moving angle, ∣∂θ of the r=0 ∂t-ray∣<900: with g(R)=(R−.5)e^−R use (|g|,|g'|,|g''|)≤(.5,1.5,2.5), t|R_t|≤2/t², t|Rθ Rt|≤4/t⁴, t|Rtθ|≤4/t². At fixed y the original angular-ray slope |∂θ ray|≤180 by |W|≤3,|Wθ|≤4.9,|Dθ|≤7 and Fθ⁴≤81/16. Summing two angle displacement terms and two θ_t terms costs <1700 r; the O(y) terms fit 8800 y. This proves |A_t(r)−A'_0|≤1700r+8800r². Simultaneously use prior |A(r)−A_0|≤48r+160r².
Radius head at b=1/2048 contributes ≤(850 b²+8800b³/3)Σ Simpson w M + (24b²+160b³/3)Σ Simpson w W_pos. W_pos = sum cA-weighted majorants [(n/t)μ_n+(n+1)μ_(n+1)] can be replaced by actual positive R_j with those outgoing weights. Exact integration caps ∫M<1.510800 and ∫W_pos<19.185842 by cA constants. Their own Simpson errors use same gamma estimate with U=1 (strictly under .0001 in each), so combined radius-head cost <.000417. At r>24, D≥(1−t)²y and direct φ/chart differentiation gives ∣A∣+∣A_t∣≤10^6(1+y)^3 e^−.16y: K≥.36y, |x_t|≤1, |ρ_t|≤1, |R_t|≤22, |V_t|≤4y, and exp factors differentiated at most linear in y. Integrating from y576 is negligible at the given precision.

### Count and source caps
For j≥51, cA_j<.91 j^-3/2<.91/357. Apply geometric sum to q^n/a[(16/3)(n/t+(n+1)q)+34], n≥102 even, giving <.000037.
For z≥96 let λ=2tz. If n≥λ/2, cA_j≤.91(0.3z)^−3/2<.006; derivative integrand ≤.006[(16/3)3.2z+34]e^−.16z. The n<λ/2 piece has Poisson probability ≤e^−λ/8 and n/t+2tz≤2.2z, giving [(16/3)2.2z+34]e^−.31z. The two positive integral bounds together <.000016. For z≤2^-16, use M≤3√z+2z² and |M_t|≤4z^1.5+6z² from R0, cosh−1 and λ sinh λ; cost <.000005. Sum the analytic errors .000492+.000417+.000037+.000016+.000005 plus negligible radius tail <.00098. Angular/radial and source-node evaluation intervals are carried explicitly, not included by optimistic projections.


## Reproduce
`node export_native_bank_for_medium_block.cjs > bank.json`

`node check_full_right_width_derivative_5over3.cjs bank.json "$PWD/certified_scalar_source_table.cjs"`

Independent replay receipt:

```json
{"rMS":15540,"zMS":35826,"radialPanels":562,"nd":2893,"angleMax":0.0033903756137160478,"radMax":0.011555039513245081,"maxNodalWidth":0.0008231677353311984,"preOmissions":[-0.022620410479086916,-0.01823426329288127],"pad":0.00098,"final":[-0.023600410499558928,-0.017254263272409257],"Fprime":[0.006211534757897409,0.008496147800011136],"strict":"I_NEG","scalarMS":1016,"sourcePrepMS":1523,"anchors":60,"elapsed":53907}
```
