# Two separated negative levels with arbitrary lower shape, and an actual N47 triple tune

Use the [physical odd antipodal one-height tree](../ELEVEN_TERMINAL_ANTIPODAL_TWO_MOMENT_LOG.md) with one direct exposed pin. This note has two distinct conclusions: a general analytic cubic allowance for two separated negative levels, and a larger physical example where the fifth sign actually crosses on cubic tuning, permitting three exact moment zeros. The latter shows the earlier fixed-weight two-negative-level fifth obstruction does not extend to arbitrary weights.

## Analytic cubic infeasibility threshold and an attainable ray criterion

Take negative levels −1 and −M with shape a and 1/2, M≥1, a≥1, and arbitrary physical positive shapes α_i≥1/2. Their negative mean magnitude is m=a+M/2, and t_j=a+M^j/2. Balance imposes s₁=m on the positive slope sums. The exact homogeneous cubic tune equation is s₃+2m s₂=6m t₂+5t₃. Since each positive slope is at most 2m, the maximum possible left side is 8m³, attained by putting all positive slope mass on one half-shape. Thus a necessary allowance is Δ_a(M)≥0, where
Δ_a(M)=8m³−6m t₂−5t₃
=−3M³+3a M²+3a(4a−1)M+a(8a²−6a−5).
The derivative is a quadratic with one positive zero; Δ_a(1)>0, and Δ_a eventually becomes negative. Therefore it has exactly one zero M_*(a)>1 in that domain and forbids cubic tuning beyond it. More precisely
Δ_a(2a)=a(20a²−12a−5)>0,
Δ_a(3a)=−5a(2a²+3a+1)<0,
so 2a<M_*(a)<3a. Above the threshold no number of positive groups rescues the cubic condition. The same result is a finite-large-scale no-go on any compact interval strictly above M_* by the finite-to-homogeneous error bound; for example the explicit Δ_a(3a) margin controls every compact [3a,L].

This is also an attainable ray criterion when sufficiently much positive shape is available. If total positive shape q≥(a+1/2)/2 and includes a half-shape path, the minimum over fixed positive mean m is m³(q^−2+2/q) by Jensen (equal positive levels), below the cubic target. Indeed the negative mean m with total shape n=a+1/2 gives target/m³≥6/n+5/n², while q≥n/2 gives min/m³≤4/n+4/n². Along the explicit family consisting of one distinguished half-shape and the remaining positive shape at a common lower slope, the target functional strictly increases from that minimum to the one-half-shape maximum as the lower slope decreases to zero. Thus if Δ_a(M)>0 there is a simple interior homogeneous cubic tune along this family, and if Δ_a(M)=0 it is attained at its endpoint allowing zero levels. A strictly interior homogeneous tune continues to finite large scales under small distinct mean-preserving within-group splits by IFT; no fifth sign was used in this criterion.

## Exact opposite fifth signs at a=20

Now fix negative slopes −1 (shape 20) and −M (shape 1/2), 20≤M≤21, and two positive groups of shape 1 and 1/2 at slopes u=m−h/2 and h respectively, 0≤h≤2m/3. The balance holds identically. Define the cubic residual
C(h,M)= (u³+h³/2)+2m(u²+h²/2)−6m(20+M²/2)−5(20+M³/2).
Its h derivative is ((3h²+4mh)−(3u²+4mu))/2, strictly negative for 0≤h<2m/3. At h=0 the positive side is ≥81000, and at equal h=2m/3 it is ≤(16/9)(61/2)³<59700; the negative target is in [59700,67264]. Thus a unique simple interior h(M) exists on [20,21]. Also C_M<0: its positive derivative contribution is ≤(9/2)m² by u≤m and s₂≤m², whereas the negative derivative target is at least 3·220+6·30·20+(15/2)·20²=7260. Hence h(M) decreases.

Here is a directed exact finite sign receipt. Use M_L=2043/100 and M_R=2044/100. At M_L, the cubic root is bracketed by [744984,744985]/100000, and at M_R by [743034,743035]/100000 (exact positive cubic sign at left in each pair, negative at right). At those intervals, the Gamma fifth expression F₅=8(A)_5 K₅^top lies respectively in
(1200000,1230000) and (−630000,−590000).
There is also a strict seventh margin on the entire enclosing rectangle M∈[M_L,M_R], h∈[743034,744985]/100000:
(A)_7 K₇^top < −20000000000000.

For exact replay of all these inequalities, set s_i=u^i+h^i/2 and t_i=20+M^i/2; construct Gamma moments X_j,Y_j by
X_0=Y_0=1, X_j=Σ_{i=1}^j binom(j−1,i−1)(i−1)! s_i X_(j−i),
and the same recurrence for Y with t_i. This is the ordinary cumulant recurrence. The fifth expression is the signed sum of X_jY_(5−j) with ascending coefficients [63,−35,−10,−6,−5,−7]. The degree-seven normalized homogeneous coefficient times (A)_7 is the analogous sum with coefficients [429,−231,−63,−35,−25,−21,−21,−33]/16. The latter row follows by expanding U=X+Y,V=X−Y in Σ_{h=1}^7 f_h binom(6,h−1)(−V)^h U^(7−h), f_h=(1/2)_floor(h/2)/floor(h/2)!. Ordinary exact rational intervals suffice (endpoint min/max for products; repeated interval multiplication for powers). The author's BigInt comparison and an independent [Python exact rational interval replay](check.py) passed the four cubic signs, both fifth intervals, and the seventh bound. The sign coefficient rows were also independently expanded from the displayed homogeneous formula. No floating sign is used.

## Actual distinct N47 with three tuned moments

Take N47, k=A=23, d=1: exposed +i direct, −i subdivided. The inactive group of negative shape 20 consists of the one inactive direct pin and 37 subdivided paths; the other negative shape 1/2 is one path. The positive shape 1 group is two paths, and positive shape 1/2 one path. The two remaining paths have zero limiting scaled slope. These are all allowed attachment counts.

At slope scale x, replace each non-singleton group's common slope by the scaled group mean plus distinct bounded offsets of weighted mean zero; within a group such offsets can be obtained by subtracting the weighted mean from any distinct arithmetic progression. Choose the two zero-scaled paths as fixed small opposite slopes. Thus balance K₁=0 is exact and all pins are distinct at sufficiently large finite x. Uniformly on a compact neighborhood of the homogeneous cubic curve over [M_L,M_R], the finite scaled moments K_j/x^j converge in value to the homogeneous ones, and K₃/x³ converges with its h derivative (all positive cluster slopes stay bounded away from zero). This follows directly by replacing U/x with Σ√(m_i^2+x^−2)ξ_i and taking the polynomial coefficients; bounded offsets give O(1/x) perturbations. The cubic simple roots therefore retune to a continuous finite h_x(M) for every sufficiently large x, with convergence uniform in M by compactness and local uniqueness. The exact opposite endpoint fifth signs persist, so IVT gives some M_x inside the bracket with K₅=0 as well. The uniformly negative seventh homogeneous margin and convergence imply K₇<0 there.

Thus there are actual distinct physical N47 antipodal pins with exact K₁=K₃=K₅=0 and K₇<0. In the [earlier resonance normalization](../ODD_ANTIPODAL_THREE_GROUP_CUBIC_THRESHOLD.md), β=12 and the first nonzero odd jet has b=β+7/2=31/2; the exact spectral exponent b−k−1/2 is −8. Restoring the nonzero odd physical ℓ=−σ and direct chord preserves this order-eight pole. This is a genuine three-moment tuning witness, not a claim of transversality of all three conditions, rank, or a leading logarithm: at this count many subsequent odd jets would have to vanish as well.
