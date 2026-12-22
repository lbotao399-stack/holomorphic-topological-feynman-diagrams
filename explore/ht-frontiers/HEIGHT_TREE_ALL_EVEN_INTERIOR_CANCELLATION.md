# Complete even-terminal cancellation at the interior spectral point

Let N=2k≥4 in the [physical one-moving-height tree](HEIGHT_TREE_TERMINAL_PARITY_AND_TOP_FORMS.md), with an analytic radial W-pushforward f(T)=Σ a_r T^r at T=|Z|²=0. The distinct nonantipodal interior-origin geometries in the circle classification provide such examples. Put σ=−1+ε, q=1−T, e=−σq, d=1−e=ε+(1−ε)T. This note proves that the complete normalized cut has at most an ε^−1/2 half-power divergence, with no logarithm. Its physical height factor ±ℓ√(1−ℓ)=±(−σ)√ε therefore makes the unstripped cut bounded on the local sheet.

## Exact atanh extractor close to e=1

Index the Wick terms by j=0,…,k−1 and p=k−1−j, so r_rad=p+3/2, m=2p+1 and the (1−ℓ)^p factor becomes ε^p in the spectral function. Write c_j=(2k−1)!/[4^j j!(2p+1)!] and b_j/c_j=(2p+1)/(2k−1). In the generalized Stieltjes transform put v=hq, then v=e z²/(1−z²). For the two numerator monomials v^l, l=m or m−1, the resulting even rational integral in z is
2 Γ(p+3/2)e^(l−p−1) ∫₀¹ u^l(1−u)^(j+m−l)/[1−(1−e)u]^k dz, u=z²,
times its Wick coefficient and (1−ℓ)^p. The two coefficients are c_j−b_j and −b_j. The denominator's master K(e)=atanh(√(1−e))/√(1−e) has cut density 1/[2√(1−e)]. Setting Z=1−du, its extraction operator on the substituted numerator polynomial is [Z^(k−1)] after multiplying by (1−Z)^−1/2. The powers of d come directly from substituting u=(1−Z)/d in that numerator. More explicitly, a coefficient of Z^a (a≤k−1) weights the master by (1/2)_(k−1−a)/(k−1−a)!, the elementary denominator-power recurrence. The 2 in the transform cancels the 1/2 in its cut.

Combining the two monomials and writing u=(1−Z)/d, the spectral integrand is precisely
ε^p Γ(p+3/2)(−1)^j d^−(k+p+1/2) [Z^(k−1)](1−Z)^(k+p−1/2)
times
[(c_j−b_j)(1−d)^p(1−d/(1−Z))^j + b_j(1−d)^(p−1)(1−d/(1−Z))^(j+1)].
Here the opposite sign from shifting j to j+1 compensates the negative second Wick coefficient. This formula has an analytic numerator in d at zero for each p, including p=0,p−1=−1. No approximation of the Wick sum has been made.

## Degree bound for the exact lower primitive

Consider an a_r T^r radial term. Change radial integration to d using T=(d−ε)/(1−ε). The lower endpoint d=ε gives the sole half-integral series: terms d^n in the analytic multiplier contribute at ε^(r+n+1/2−k) times (1−ε)^−r−1 and coefficients. The exact lower primitive coefficient is Beta(r+1,k+p−1/2−n−r); it follows by expanding (d−ε)^r and integrating the half-integer powers. Equivalently it is the incomplete-beta residue, with fixed nonzero upper endpoint giving an analytic germ. All these series converge for sufficiently small ε by the same analytic numerator argument as in the odd-terminal proof.

Within the d^n coefficient put n=a+b, the powers taken from the two bracket factors. The Z extractor is
[Z^(k−1)](1−Z)^(k+p−1/2−b)= (−1)^(k−1)Γ(k+p+1/2−b)/[Γ(k)Γ(p+3/2−b)].
Multiply by the radial beta and Γ(p+3/2). Aside from factors independent of p,a,b, this gives Γ(k+p−1/2−n−r) times
(Y)_(b,falling) (Y+k−1−b)_(a,falling), Y=p+1/2.
Indeed Γ(p+3/2)/Γ(p+3/2−b) gives the first product, and Γ(k+p+1/2−b)/Γ(k+p+1/2−n) gives the second. The other signed coefficient is (−1)^(n+j+k−1)=(−1)^(n+p); the factors (−1)^n are independent of p.

Define F_n(Y,J) to be the sum of this product against binom(k−1−J,a) binom(J,b) over a+b=n. Its degree in p after Y=p+1/2, J=j=k−1−p is at most n, and the degree of F_n(Y,j+1)−F_n(Y,j) is at most n−1. For the proof, write the product as
∏_{i=0}^{n−1} [Y+k−1−i−(k−1)1_(i<b)].
The coefficient of Y^(n−h) is a polynomial in b of degree ≤h: the change in the s-th power sum of offsets when b changes from zero is a sum over i<b of the difference of two shifted s-th powers, a degree-(s−1) polynomial in i; thus it has degree ≤s in b. Newton identities give the claim for elementary symmetric coefficients. Each b polynomial of degree ≤h is a sum of falling factorials b_(d,fall), d≤h, whose weighted Vandermonde moment is
Σ_{a+b=n} binom(k−1−J,a)binom(J,b) b_(d,fall) = (J)_(d,fall) binom(k−1−d,n−d).
It is polynomial of degree ≤d in J and its unit finite difference drops degree by one. For the only divergent rows of interest n≤k−2, the formula has ordinary upper integer k−1−d≥0, and is valid also at p=0 by formal binomial expansion. This establishes both degree bounds.

The Wick mixture is c_j F_n(Y,j)+b_j[F_n(Y,j+1)−F_n(Y,j)]. Since b_j/c_j is affine in p, the degree after factoring c_j remains ≤n. If the radial Jacobian factor (1−ε)^−r−1 supplies further ε-order m, set ν=n+r+m. In the gamma numerator write
Γ(k+p−1/2−n−r)=Γ(k+p−1/2−ν)(k+p−1/2−ν)_m.
After factoring the gamma with ν, the row polynomial has degree ≤n+m≤ν.

## Shifted Chu–Vandermonde and the physical conclusion

Use
c_j=c_(k−1)(−1)^p (1−k)_p /[(3/2)_p p!]
and cancel the (−1)^p extraction sign. At half-power exponent ν+1/2−k the complete coefficient is a linear combination of sums
Σ_{p=0}^{k−1} [(1−k)_p (k−1/2−ν)_p/((3/2)_p p!)] P_ν(p),
where deg P_ν≤ν as just proved. Expand P_ν in falling factorial degree d≤ν. Shift p by d and apply Chu–Vandermonde. The resulting factor is (2−k+ν)_(k−1−d), which contains zero for ν≤k−2 since d≤ν. Thus all half-powers below −1/2 cancel exactly. Finally the local series has the form
C_(2k)(σ)= ε^−1/2 B(ε)+A(ε),
A,B analytic at zero. The [odd-terminal case](HEIGHT_TREE_ALL_ODD_INTERIOR_CANCELLATION.md) and this even local analytic-density case both have no logarithms from this interior origin. After restoring the physical prefactor ±(−σ)√ε, the actual unnormalized local cut is bounded and has an analytic part plus √ε times an analytic part; a genuine branch requires A not identically zero. The [six-terminal near-antipodal but still interior example](SIX_TERMINAL_HEIGHT_TREE_PHYSICAL_BRANCH.md) gives an explicit nonzero A(0); the present general theorem does not assume such nonvanishing or assert it for all shapes. It also does not apply to the boundary-origin q=1 geometry with nonanalytic radial density, or to the strict short-arc endpoint q_*<1.
