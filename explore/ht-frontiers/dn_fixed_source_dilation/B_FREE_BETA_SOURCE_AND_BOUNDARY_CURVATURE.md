# b-free exact Beta–rational source reduction and positive boundary Hessian

Actual compensated Gaussian fixed DN; use physical fixed width w, source b, and r²=L as in the linked certificate Integrate b analytically, *before* radial/angle computation. On the entire w interval [25/16,500/313], the constant C_D boundary's contribution to physical F'' is in [.17014443269,.77536217414] including all modes. This is one signed contribution only; the active radial contribution is not included and may substantially subtract. It gives no full F″ sign, stationary location, or root count.

## Exact source integration
Set a=w+1/w, q=2/a,c=w/a=w²/(1+w²), K4=(b/(b+wL))⁴, μ_n=e^(−ab)(2b)^n/n!, n=2j. For R_j(wb)=Δ_j+∫ρ_j(X) E_T[1−exp(−wbXT)] dX, apply the exact positive identity K4=b⁴/6∫₀∞ s³ exp[−s(b+wL)]ds. The b integral is a Gamma integral with power n+4 and decay rate a+s, or shifted a+s+wXT. Divide by the original rate factor, then set s=a u with V=u/(1+u). With Beta(4,n+1) law normalized by (n+4)!/(6n!), this gives
 ∫db μ_n K4 R_j = (q^n/a) E_V [e^(−(1+w²)L·V/(1−V)) (Δ_j+∫ρ_j(X) B_(n+5)(c(1−V)X) dX)],
 B_m(y)=E_T[1−(1+yT)^−m].
For C_D source without K4, ordinary Gamma power n instead gives (q^n/a)[Δ_j+∫ρ_j B_(n+1)(cX)]. The weight w from dz is outside both, so prefactor c q^n is exact in F(w). All rearranged terms before signed active multiplication are nonnegative; Gamma transformations can be justified by Tonelli or equivalently by factoring the rates before subtraction. No derivative through an unverified normalization.

## Positive scalar rational recurrence
T=x² with law (4/π) x²/(1+x²)² dx, x≥0. Put s=√y; h_m=1−B_m. h_1=(1+s)^−2: start ∫x²/[(x²+b²)(x²+a²)]dx=π/[2(a+b)] on [0,∞); differentiate b, set b=1,a=1/s and include 1/s² from (1+s²x²). At s=0 use limit. Direct differentiation gives h_(m+1)=h_m + y h_m'/m. Thus with h_m=P_m(s)/(1+s)^(m+1),
 P_(m+1)=[1+(m−1)s/(2m)]P_m + s(1+s)P'_m/(2m).
The complementary numerator ((1+s)^(m+1)−P_m) follows **the same positive recursion**, starting 2s+s² (operator takes (1+s)^(m+1) to (1+s)^(m+2)). The evaluator computes both via positive coefficients, not cancellation between h and 1.
For k≥1 use D_(m,k)=E[(yT)^k(1+yT)^−m−k]. If D_(m,k)=P_(m,k)(s)/(1+s)^(m+k+1), its recursion is
 P_(m+1,k)=[m+(m−k−1)s/2]/(m+k) P_(m,k) +s(1+s)P'_(m,k)/(2(m+k)).
k=1 seeds at m=1,2 are s and 3s/4. k=2 seeds at m=1,2,3 are s/4+s², s/8+5s²/8, 5s/64+15s²/32+5s³/64. Later maps preserve coefficient signs. Independently authenticate all 106 m rows by exact polynomial identities D_(m,k)=Σ_l (-1)^l binom(k,l)h_(m+l), plus P_m/complement sum. y B_m'=m D_(m,1), y² B_m''=−m(m+1) D_(m,2). Thus H_m=Δ+∫ρ B_m(c α X) at any fixed α∈[0,1] is nondecreasing and concave in w>1, since c'>0,c''<0. No spectral derivative cancellation.

## Boundary Hessian certificate
For m=n+1, x=w², H=Δ+∫ρ B_m(cX), D̄_k=∫ρ D_(m,k)(cX). Its boundary Hessian is C_D c q^n/[w²(1+w²)²] times
 (n+1)[n(x−1)²+2−6x]H + m[4n+10−(4n+6)x] D̄_1 − 4m(m+1) D̄_2.
This follows exact log derivatives of c q^n=2^n w^(n+2)/(1+w²)^(n+1) and the just-derived H chain rule. The f'' poly has n=2 interior minimum at x=5/2 and n≥4 monotone in x on this band; explicitly guard both cases. c q^n increasing for n=0, decreasing for n≥2 on whole w band. β exact mode masses on 96 sqrt-X bins by directed binomial CDF; evaluate B by monotonicity positive endpoint rational and D_k positive rational hull at 2^144. Machin 16 atan(1/5)−4 atan(1/239), directed 384-bit, independently validates the 50-decimal π enclosure used for C_D: [true,true].
All j=0…50 are enclosed over the entire closed w range, not selected w samples. For j>50, cA≤.91/357, q≤800/881, c C_D<1.01, x≤2.56, w²(1+w²)²>28, and mD̄1≤H≤cA, m(m+1)D̄2≤2H. The last inequalities follow (1+yT)^−m as expectation e^(−yT Γ_m), Γ_m∼Gamma(m,1), with monomial e^- suppression as for pin L. Positive geometric polynomial summation gives entire omitted boundary Hessian magnitude <.00092223. Literal replay:
{"rowChecks":106,"modes":51,"value":[0.8942262566955175,0.9274737816345965],"slope":[-0.30896584091961743,-0.16806633123768225],"truncatedBoundaryCurvature":[0.17106666206019028,0.774439944762231],"tail":0.0009222293679310303,"fullBoundaryCurvature":[0.17014443269225926,0.7753621741301621],"elapsed":3122}
Portable script adjacent takes original j≤50 native authenticated bank JSON from previously frozen exporter. No erfc/vector scalar is needed here. Future remaining work is the active radial + V Beta integral, with exact positive Gaussian radial moments and normalized V terminal control; no global full curvature claim from this result.

## Exact sign of the high-mode boundary terms
The modal boundary Hessian is positive for every j≥5 on this entire width interval. In its formula, 4n+10−(4n+6)x<0, x=w²≥625/256, so mD̄1≤H and m(m+1)D̄2≤2H give the lower numerator H·P(n,x), P=n(n+1)(x−1)^2+6n+4−(10n+12)x. For n≥10, ∂xP>0 on x≥625/256, since its lower bound at n=10,x=625/256 is positive and increases with n. Also P(n+1,x)−P(n,x)=2(n+1)(x−1)^2+6−10x increases in x on this half-line and is positive at n=10,x=625/256. Finally P(10,625/256)>19. Thus P>0 and H>0, e.g. from the positive true deficit for j≥1. This upgrades the earlier certified full boundary lower endpoint to its finite lower endpoint .17106666206019028, since the j>50 tail cannot subtract; the upper bound and active radial uncertainty are unchanged. It is not a sign theorem for the full F''.


The independent Node CLI replay returned [0.17014443269225926,0.7753621741301621] for the conservative all-mode boundary Hessian before using the analytic sign improvement. Applying the proved nonnegative high-mode tail gives boundary contribution >0.17106666206, with the same upper bound. Reproduce by writing the authenticated native mode bank with `node export_native_bank_for_medium_block.cjs > bank.json`, then `node check_b_free_beta_boundary.cjs bank.json`. This does not bound the remaining signed radial term.
