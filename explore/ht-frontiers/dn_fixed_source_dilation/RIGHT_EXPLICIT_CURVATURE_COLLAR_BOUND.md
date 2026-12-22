# Explicit physical curvature collar via absolute derivative envelopes

Actual fixed Gaussian DN profile I(t)=F(1/t). On 31/50≤t≤16/25:
 |I'''(t)|<20526,  |F'''(1/t)|<2100.
This is an analytic Lipschitz conclusion, not yet an evaluation of I'' or F'' at any point. If the separate directed point-curvature checker establishes F''(400/253)≥L>0, it implies strict positive F'' for |w−400/253|<L/2100 within [25/16,50/31] and at most one stationary point there. No claim that this explicit tiny collar contains a stationary point or the minimum from the wider known bracket.

## Original-ray third derivative

For H=D^(-1/2), v=m sqrt(y) H, put q_t=t²y/D∈[0,1]. Taylor H(t+δ)/H(t)=(1+2q_tδ/t+q_t(δ/t)²)^(-1/2); first three derivatives obey |H^(k)|≤C_k H/t^k, C=(1,1,2,6). The normalized derivative polynomials in q_t are −q_t, 3q_t²−q_t, 9q_t²−15q_t³, giving the stated maxima. Because m is affine t and sqrt(y)H|m_t|≤1/t, with x=|v| one gets |v_t|≤(1+x)/t, |v_tt|≤2(1+x)/t², |v_ttt|≤6(1+x)/t³. Expanding the chain rule for h=y^−1/2 Φ(v) gives the third derivative envelope
 [8+24x+34x²+26x³+12x⁴+4x⁵]e^−x²/(t³ sqrt(y)) ≤57/(t³ sqrt(y)).
For E(v)=exp(−v²), its full third derivative along t is dominated by [12+48x+84x²+92x³+60x⁴+24x⁵+8x⁶] e^−x²/t³. On x≥0, x^k e^-x² maxima for k=1,…,6 are bounded by (.5,.375,.5,.55,1,1.5), proven by x=√(k/2) extremum and rational e lower. Include H'''E, 3H''E_t and 3H'E_tt, using E_t≤1.75/t and E_tt≤16/t² from the earlier curvature package; this proves |G_ttt|≤250 d^−1/2/t³.

For outside original Gaussian damping exp(−u²y), t derivatives order (0,1,2,3) are bounded by (1,2/(e|u|),3/u²,18/|u|³) via exact derivative polynomials in k=u²y and Gaussian suppression. For outside primitive polynomial u exp(−u²y), weighted integrals with y^−1/2 of absolute derivative orders (0,1,2,3) are (√π,2√π/|u|,6√π/u²,36√π/|u|³), by elementary gamma integrals. E.g. third derivative polynomial in (u,y) is 8u⁴y³−24u²y²+6y. Combine established h,H derivative bounds, t≥31/50, |u+|≥.36, |u−|≥1.62, exact original angular masses and kernel K≤1 for primitive:
 each Gaussian contributes at most (C_D/2)[250/t³+132/(e t²|u|)+27/(t u²)+18/|u|³];
 each primitive contributes at most (5/4)[57√π/t³+42√π/(t²|u|)+27√π/(t u²)+18π/|u|³].
Using C_D<7/5, π<22/7, √π<9/5, 1/e<3/8 proves |U_ttt|<6532, with same original unsigned masses for dominated differentiation. Previously |U|<16/3, |U_t|<37, |U_tt|<400.

## Source absolute integrated derivatives

For μ_n on z>0, normalized Gamma variable Y=(1+t²)z has shape n+1. The t score s=n/t−2tz = γn−q+qW with γ=(1−t²)/(t(1+t²))≤.72, q=2t/(1+t²)≤.91, W=n+1−Y. E[W²]=n+1, E[W⁴]=3(n+1)²+6(n+1). Hence ||s||_2≤.72n+.91+.91√(n+1), and ||s||_3≤.72n+.91+.91·1.74√(n+1), using the fourth moment and 9^(1/4)<1.74. Also ||s'||_2≤ n/t²+2 sqrt((n+1)(n+2))/(1+t²), and |s''|=2n/t³. Thus weighted absolute μ derivative integrals divided by q^n/(1+t²) are bounded, for orders 0…3, by 1, ||s||_2, ||s||_2²+||s'||_2, and ||s||_3³+3||s||_2||s'||_2+2n/t³. This follows from μ'=μs, μ''=μ(s²+s'), μ'''=μ(s³+3ss'+s''); no cancellation assumed in the derivative tails.

Exact cA_j=E_{Beta(3/2,7/2)}[(1−2X)^(2j)] computed by rising moments and signed binomial integer arithmetic through j=48. Use exact monotonic cA_j≤cA_48 for remaining j. The program sums finite rational terms with upper roots (ceilings to hundredths), t≥31/50 and q≤800/881; for tail n≥98 use sqrt(n+1)≤.11n and sqrt((n+1)(n+2))≤n+2, hence only geometric-polynomial sums. Then ∫|∂_t^k M| upper caps are ≤1.102,3.861,36.628,868.580 for k=0,1,2,3. Uniform dominated differentiation follows on compact band from these absolute envelopes (also direct e^-αz times Poisson and bounded n-moments). Combine Leibniz and prior U bounds:
 |I'''|≤(16/3)M_3+3·37 M_2+3·400 M_1+6532 M_0 (audit uses the smaller exact U3 rational sum); and similarly lower derivatives. Physical chain formula F'''(1/t)=−t⁶ I'''−6t⁵ I''−6t⁴ I'. All numerical cap comparisons are exact rational integers, results below.

Receipt: {"U3":6531.004066,"M":[1.101614,3.860716,36.627423,868.579324],"I1":61.350212,"I2":921.684955,"I3":20525.573631,"F3":2066.054836,"exact":true}
Standalone exact Node audit adjacent; source masses, derivative collars, and count normalization are those of the same physical DN Gaussian profile. Combine this with the independent full replay in [the physical point-curvature certificate](FULL_RIGHT_CURVATURE_POINT_AND_COLLAR.md).
