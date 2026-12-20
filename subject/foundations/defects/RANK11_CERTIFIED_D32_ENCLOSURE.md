# Certified deterministic enclosure for the named rank-eleven localized amplitude

> **Normalization audit:** Absolute prefactors of articulated assemblies are provisional pending a comparison between the original real Schwinger measure and the closed surrogate. Relative ratios and standalone blocks are separate. See the [index notice](../../../HT_EXACT_REDUCTIONS.md).


Using the exact compact integral of RANK11_NAMED_MIXED_REDUCTION.md, combining D64 reference cells and D32 mixed cells gives the enclosure

    0.01115030424803 < R₂ < 0.01312238702731,
    0.0178519 < r < 1/sqrt(2),
    0.00003586056749 < |K_named| < 0.00009490892457.

The decimal endpoints are outward; the replay checks exact integer certificates underneath them. This is a uniform-cell deterministic interval enclosure, not a sampling or quadrature convergence estimate. The mixed bound uses h_lo with numerator s (not 2s), and the two exact grids are identified below. The last interval refers to the named localized **full physical label**, incorporating both reference and mixed terms. Its previously established finite-width error must be added separately.

## Analytical deletion of the difficult mixed core variables

In the normalized weighted expectation of the previous note, write r0=x/C, z0=z/C, and in this paragraph divide a,p,q by C. Put s=Σ ear conductances / C and L=(a+1)(p+q)+pq. From the Schur formulas, N≥L, Δ_E≥L, and p+q≥4s. Thus

    Δ_M/L ≤ 1+4r0/(p+q)+4z0/(p+q)+4z0/(a+1)
          ≤ 1+(r0+z0)/s+4z0,
    F_M ≥ r0 [1+(r0+z0)/s+4z0]^(-3/2).

On the deleted-core event m=B l+(1−B)m_local≤1/2, we have z0≤ bc/A≤m/[4(1−m)]≤1/4: indeed C=R v+(1−R)A and bc f/D=bc(1−R), so z0≤bc/A, and bc≤m²/4. This event has ν mass exactly one half by terminal inversion l,m_local↦1−l,1−m_local, preserving the exact measure. Its integral of r0 is exactly one quarter by passive interchange, which preserves the event and sends r0 to 1−r0. Since r0≤1, we obtain the deterministic pointwise-in-ear lower average

    E_ν F_M ≥ h_lo(s) = (1/4)[2+5/(4s)]^(-3/2).

For an independent upper average use Δ_M≥r0 Δ_E+(1−r0)L and N≤Δ_M, giving F_M≤r0/[r0+(1−r0)θ]^1/2 with θ=L/Δ_E≥s/(1+s). Passive swap and concavity in r0 of x/[θ+(1−θ)x]^1/2 give

    E_ν F_M ≤ h_hi(s) = 1/sqrt[2(1+s/(1+s))].

These two inequalities integrate the deleted-core probability out analytically, avoiding any unbounded-density or rounded endpoint cubature in those four variables. The older strict upper r<1/sqrt 2 remains better for a ratio than separately dividing the independent D32 mixed upper by the smaller reference lower. The independent mixed upper is useful in the final named-amplitude interval and is not conflated with the ratio upper.

## Five-dimensional dyadic cell certificate

Take independent variables t~Beta(3,3), w~Beta(1,2), v~Uniform(0,1), and φ_i uniform in (0,π/2). The corresponding Dirichlet variables are ρ=(1−t)w, z_1=(1−t)(1−w)v, z_2=(1−t)(1−w)(1−v), and t. Let α_i=sin²φ_i and P=v/α_1+(1−v)/α_2, Q=v/(1−α_1)+(1−v)/(1−α_2). Set

    A=(1−w)/4 · [1/w+(1−t)/t],
    B=(1−t)(1−w)^2/(4wt),
    G=[1+A(P+Q)+BPQ]^(-1/2),
    s=(1−t)(1−w)/t.

Both A and B decrease in each t,w. For each cell, bound P,Q separately by using the appropriate extreme α values and taking min/max at the two v endpoints (a convex affine mixture). All expressions have nonnegative coefficients and G decreases in each of A,B,P,Q. Set the lower G to zero on cells with t=0,w=0 or a split-angle boundary where a required denominator can vanish. The upper bound uses finite monotone endpoint values there. The lower h_lo increases in s and upper h_hi decreases; thus each respective product G bound is multiplied by h_lo or h_hi at the same smallest-cell s, computed at largest t,w.

Put n=32, L=2^23. Each t cell probability is [CDF(i+1)−CDF(i)]/n^5 with CDF(i)=10 i³n²−15 i⁴n+6 i⁵. Each w cell has probability [2(n−j)−1]/n², and each remaining coordinate uses mass 1/n. The angle edge values α are enclosed by exact rational inequalities: Machin's formula 16 atan(1/5)−4 atan(1/239) gives π bounds via alternating rational terms, then the cosine Taylor alternating remainder on [0,π] bounds (1−cos(π i/n))/2. Round these outwards to 40-bit dyadics. No transcendental floating-point function enters those edge bounds.

The replay uses round-to-nearest IEEE binary64 for the fast positive cell arithmetic, followed by explicit multiplicative guard 2^-40 and floor/ceil on grid 1/L. All inputs in the cell operations are exact dyadics, subtractive differences only involve 1 minus these exact dyadics, and every positive expression uses fewer than 100 rounded operations including the binary64 square root. All its positive intermediates are normal (directly from grid denominators and the 40-bit split edges); exact zeros are handled separately. Under correctly rounded basic operations (standard IEEE binary64 here), a product/quotient error is bounded by (1±2^-53) at each node and positive sums preserve the largest accumulated relative error. The largest possible accumulated error, even doubling a bound for a reused factor, is less than 2^-40 by a wide margin (a simple expanded expression bound <256 operations suffices). Thus floor/ceil after padding are truly outward, not a presumed residual margin. Quantized cell values are summed as exact integers with their exact probability numerators; the intermediate grouped sums are below 2^54, within signed int64. The final totals use Python integers and fractions. The same arithmetic enclosures apply to h products (write h_lo as g sqrt g/4 with g=s/(2s+5/4), avoiding division by zero at s=0).

The four resulting exact fractions, lower/upper for E G and for E(G F_M), are respectively

    a=120549532733590594701/590295810358705651712,
    b=333677212094715038509/1180591620717411303424,
    c=345706461806179835/73786976294838206464,
    d=52028981248465748155/295147905179352825856.

Therefore a/20<R₂<b/20, r>c/b, and (a+2c)/6480<|K_named|<(b+2d)/6480, exactly. Use check_rank11_certified_D32.py to regenerate and assert these D32 fractions. The D64 reference run uses the same method with n=64 and L=2^20, and gives sharper reference lower/upper limits a64=33699726755031412791977/151115727451828646838272 and b64=19829990615358102377979/75557863725914323419136. Reproduce these using check_rank11_certified_R2_D64.py. Substitute a64,b64 for a,b in the previous inequalities while keeping c,d from D32 to obtain the displayed combined intervals. The exact c/b64 is 354003416889528151040/19829990615358102377979 and the combined named interval is bounded by 35115740422589525396137/979229913887849631512002560 and 46468829014572565433339/489614956943924815756001280.

## Sharper ratio via same-cell residuals

For a proposed ratio r_*, bound the signed integral of (h−r_*)G directly rather than dividing two independent Darboux bounds. In each t,w cell the scalar h bound does not depend on the other three variables; aggregate their positive G cell bounds first. If the scalar upper coefficient is negative, its upper product uses G lower, and conversely. Treat the lower coefficient symmetrically. This keeps the cancellation between reference and mixed terms within every cell. Quantize h separately on the same dyadic grid and perform the remaining signed products entirely in integer arithmetic. check_rank11_certified_ratio_residual.py reproduces the two strict residual signs: for lower at r_*=21/1000 the integer is +2650291786137639105953791360 (positive denominator suppressed), and for upper at r_*=16/25 it is −4252534094291713105578034576. Thus 0.021<r<0.64. Combining with D64 and retaining the best lower bound from the direct D32 mixed numerator, the named localized magnitude satisfies the sharper interval

    0.00003586056749 < |K_named| < 0.00009234272353.

No independent mixed lower/upper endpoint has been used to infer a stochastic error. The finite-width error is still separate.
