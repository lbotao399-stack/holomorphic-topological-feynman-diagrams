# Complete interior cancellation for every even terminal count

Use the actual signed one-moving-height tree, N=2k≥4, with an analytic radial density f(T) at T=1−q=0. This holds throughout the distinct nonantipodal interior-origin pin chamber by [the analytic interior density proof](INTERIOR_ANALYTIC_DENSITY.md). Put ε=1+σ, D=ε+(1−ε)T and e=−σq, so 1−e=D. The normalized even cut has finite sum of Laurent channels; below the entire potentially divergent row list is determined without guessing from N4 or N6.

## Exact Euler reduction of each Laurent channel

Use p=0,…,k−1, m=2p+1, j=k−1−p, r_st=p+3/2 and write w_p=b_j/c_j=(2p+1)/(2k−1), c_j=(2k−1)!/[4^j j!(2p+1)!]. The original transformed Euclidean z numerator over (1−(1−e)Y)^k, Y=z², was given in [the even rational reduction](EVEN_ALL_TERMINALS.md). For a loss s from its maximum degree N_p=k+p, the ratio between the K-reduction coefficients of Y^(N_p−s) and Y^N_p, apart from D^s, is
(p+1/2)_(s,fall)/(k+p−1/2)_(s,fall).
This follows directly from the generalized binomial formula for those coefficients. Expanding the two signed numerator terms in reverse degree and factoring the leading K coefficient therefore gives the normalized polynomial
(1−w_p)(1−D)^p ₂F₁(p+1−k,−p−1/2;C_p;D)
+ w_p(1−D)^(p−1) ₂F₁(p−k,−p−1/2;C_p;D),
where C_p=1/2−k−p. The two hypergeometric sums before transformation terminate, and the possible (1−D)^−1 in p=0 is harmless at D=0.

Euler's identity for ₂F₁ cancels the displayed prefactors exactly. The resulting polynomial is
L_p(D)=(1−w_p)₂F₁(−2p−1/2,1−k;C_p;D)+w_p ₂F₁(1/2−2p,1−k;C_p;D).
Both transformed sums terminate at degree k−1. In particular the complete original signed spectral channel, not merely its maximal part, is
(−1)^p Γ(p+3/2)c_j binom(k+p−1/2,k−1) ε^p D^(-p−k−1/2) L_p(D).
This follows initially for small D from the rational reduction, then wherever the continued form is defined. Consistency checks: at k=2 the p=0 polynomial row in units Γ(3/2) is [9/4,−1/4], and at k=3 the three rows are those in [the N6 physical witness](N6_INTERIOR_POSITIVE_FINITE_PART.md).

## Off-diagonal cancellation

For a density coefficient f_r T^r and correction D^a in L_p, the cutoff integral contributes a half-power with exponent ν+1/2−k, ν=r+a, up to the common analytic multiplier (1−ε)^(-r−1) from scaling t=(1−ε)T. Its branch coefficient is the local beta factor
B_E(r+1,k+p−1/2−a−r),
under analytic continuation if needed. The denominator parameter is half-integral, so no resonance occurs. This branch coefficient can equivalently be obtained by expanding the finite lower primitive in D; either calculation gives the same beta factor. The upper cutoff contributes an analytic germ.

Use Γ(p+3/2)c_j=√π(2k−1)!/[2·4^(k−1)(k−1−p)!p!]. For the correction coefficient D^a, binom(k+p−1/2,k−1)/(C_p)_a equals (−1)^a Γ(k+p+1/2−a)/[Γ(k)Γ(p+3/2)]. This gamma numerator cancels the beta denominator. Hence, after extracting factors independent of p, the signed sum over channels equals
Σ_(p=0)^(k−1) [ (−(k−1))_p (k−1/2−ν)_p / ((3/2)_p p!) ] Q_a(p),
where
Q_a(p)= (−2p−1/2)_a + w_p[(1/2−2p)_a−(−2p−1/2)_a]
is a polynomial of degree at most a. The difference drops degree by one and w_p is linear. Expand Q_a in falling factorials p_(d,fall), d≤a. Shifted Chu–Vandermonde contributes the factor (2−k+ν)_(k−1−d). For ν≤k−2 this factor contains zero, because d≤a≤ν. Thus every such row, including every off-diagonal channel correction to analytic density monomials, vanishes. Multiplication by the common analytic (1−ε)^(-r−1) cannot restore a smaller-order row.

Analytic density and local finite cutoff give convergent germs A(ε), B(ε); the entire normalized cut is exactly A(ε)+ε^−1/2 B(ε), not merely an asymptotic cancellation of the top slot. Indeed each channel's lower primitive has an analytic Taylor series times ε^(1/2−k), and the finite list of initial coefficients just proved vanishes. The exterior region is analytic. Restoring the physical factor Hℓ^(3/2)=±ℓ√ε therefore gives a bounded analytic function plus √ε times an analytic function. No physical pole or logarithm remains anywhere in this analytic-density geometry.

The normalized ε^−1/2 row can involve f₀,…,f_(k−1) only. The coefficient of f_(k−1) in that row, using a=0 and ν=k−1, is exactly 2(k−1)!Γ(3/2), nonzero. This is a local density invariant of the first normalized half row, though restoration turns that row into an analytic constant. The actual restored first half-power comes from the global normalized analytic constant. It is the finite-part integral of the p=0 channel at ε=0 alone (all p>0 channels have an explicit ε^p and a regular analytic sector); equivalently it pairs f(T) with T^(−k−1/2)L₀(T), with the exact positive top normalization Γ(3/2)c_(k−1) binom(k−1/2,k−1). Its sign or nonvanishing does not follow from the canceled rows or from the local jet; the N4 and N6 proofs remain individual geometric witnesses. No assertion that all higher k admit a nonzero half-power is made.

Replay the channel recurrence with `node check_even_interior_cancellation.cjs`. The [explicit all-even witnesses](EVEN_INTERIOR_DISTINCT_WITNESSES.md) prove nonvanishing somewhere at each count; this theorem alone is a cancellation statement.
