# A physically normalized N11 antipodal log tuned through two exact moment zeros

In the odd height tree use antipodal exposed pins +i (direct) and −i (subdivided). Put the eight inactive unmoved pins at z(m)=(1+im)/√(1+m²):
one direct slope −x; six subdivided slopes −x+jη for j=−3,−2,−1,1,2,3; and one subdivided slope +9x, with η=10^−14. Let
x_L=44272/100000, x_R=44274/100000.
The pins are distinct throughout this interval, with all inactive real parts positive. Thus this is the antipodal boundary-origin geometry, β=3, k=5 and d=1. The physical chord from +i to the inactive direct pin does not vanish.

Normalize each moment coefficient κ_n from [the exact odd antipodal moment criterion](ODD_ANTIPODAL_LEADING_LOG_MOMENT_CRITERION.md) by the positive common radial factor E[v^(n/2)], with v∼Beta(5/2,1/2), and call it K_n. This normalization affects neither zeros nor signs. We prove an x_*∈(x_L,x_R) at which κ₁=κ₃=0 and κ₅<0, giving a genuine leading log after the actual Wick sum.

## Exact finite grouped calculation

First set η=0 only for the arithmetic grouping. The positive-slope share Z has Beta(1/2,9/2). Then
U=u+(w−u)Z, V=x(10Z−1), u=√(1+x²), w=√(1+81x²).
Hence
M_{r,s}=E[U^r V^s]
=x^s Σ_{i=0}^r Σ_{j=0}^s binom(r,i)binom(s,j) u^(r−i) (w−u)^i (−1)^(s−j) 10^j (1/2)_(i+j)/(5)_(i+j).
The active factor generating coefficients are f_h=(1/2)_floor(h/2)/floor(h/2)! because √[(1+t)/(1−t)]=(1+t)(1−t²)^−1/2. The exact finite normalized coefficient rule is
K_n=Σ_{h=0}^n Σ_{a=0}^{floor(h/2)}
 f_h (−1)^(n−h) binom(−h,n−h) binom(h,2a)(−1)^(h−2a)
 × [(1/2)_a/((5+n−2a)/2)_a] × M_{n−h,h−2a}.
The beta ratio here follows by dividing the raw angular v moment by E[v^(n/2)]; all remaining quantities are exact rational combinations of x,u,w. No fitting or computed curve rank is involved.

A direct exact rational interval evaluation gives
K₃(x_L)∈(1/100000,2/100000),
K₃(x_R)∈(−2/100000,−1/100000),
K₅([x_L,x_R])⊂(−3,−1).
For reproducibility, the following short pseudocode specifies the entire evaluation; all endpoints and operations are rational. For a square-root argument interval [a,b], use [isqrt(floor(a·2^192))/2^96,(isqrt(floor(b·2^192))+1)/2^96], where isqrt is unsigned floor integer square root. For Apow(A,n) multiply A by itself n times, preserving the closed interval. Use endpoint min/max for every interval product, and add endpoints for addition. Then:

1. For X=[x_L,x_L], [x_R,x_R], or [x_L,x_R], compute U=sqrt(1+X²), W=sqrt(1+81X²) and D=W−U.
2. For each required pair r,s, start J=[0,0]. For i=0,…,r and j=0,…,s, add
   Apow(U,r−i)·Apow(D,i)·binom(r,i)binom(s,j)(−1)^(s−j)10^j (1/2)_(i+j)/(5)_(i+j)
   to J, then return Apow(X,s)·J.
3. For n=3,3,5 respectively, sum these returned intervals with the exact finite K_n coefficients. Compare the final endpoints with the displayed rational enclosure bounds by integer cross-multiplication.

This procedure was executed by exact BigInt rational arithmetic. Approximate endpoint displays, not used for deciding the inequalities, are K₃(x_L)=1.4715971568×10^−5, K₃(x_R)=−1.4952385262×10^−5, and K₅([x_L,x_R]) enclosed by about [−2.080482,−2.071978].

## Explicit distinct split and physical nonzero

When η=10^−14 the slope shifts preserve the weighted sum of slopes exactly: the six shifts cancel pairwise and the grouped slopes already balance. Thus E[V]=0 and κ₁=0 identically for all x. The square root map m↦√(1+m²) is 1-Lipschitz, so both U,V shift pointwise by at most 3η on the shared original simplex of inactive angles. Throughout the stated bracket, |U|,|V|, including both grouped and split, are bounded by 5. Telescoping each product gives |Δ M_{r,s}|≤(r+s) 5^(r+s−1)·3η≤9375η for r+s≤5. In the normalized K_n sum each f_h and beta ratio is at most one in absolute value; each |binom(−h,n−h)|≤6 for n=3,5, |binom(h,2a)|≤10, and there are at most 15 nonzero summands. The exact absolute coefficient sums are 35/12 for K₃ and 1415/128 for K₅, both below the elementary bound 900. Hence |ΔKₙ|≤900·9375η<10^−7. The endpoint signs for K₃ and the strictly negative uniform K₅ interval therefore persist at the explicit distinct η. By continuity there is a tuned x_* in the open bracket, with K₃=0 and K₅<0. A choice of root x_* is algebraic: the exact split K₃ is algebraic over Q(x) since it is a finite polynomial in slopes and their square roots; its nonzero values at the endpoints show it is a nonzero algebraic element. It is integral over Q[x] (each square root satisfies a monic polynomial and all remaining coefficients are rational polynomials), so its field norm is a nonzero polynomial in Q[x]; at a tuned specialization one of the conjugate factors is zero. No root uniqueness is required.

The analytic even radial jets cannot leave diverging half-powers by the [all-odd cancellation theorem](HEIGHT_TREE_ALL_ODD_INTERIOR_CANCELLATION.md). The odd jets κ₁=κ₃=0 remove all poles below the resonance J=k+d−1=5. The exact nonzero κ₅ generates the resonance at b=β+5/2=11/2=k+1/2. By the exact leading log criterion, in local normalization
√σ C₁₁(σ)=−(945/32) B κ₅ log(1+σ)+O(1),
whose log coefficient is positive. The physical prefactor proportional to ℓ=−σ and the direct chord are nonzero at this point, and √σ is a nonzero analytic local factor. Hence the unstripped N11 cut genuinely has a leading logarithmic branch with two tuned moment zeros and no preceding poles. No Picard–Fuchs or generic rank is asserted.
