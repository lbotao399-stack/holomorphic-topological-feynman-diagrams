# Quantitative skew transfer at the open-antipodal N4 endpoint

Use the actual N4 two-direct-pin first-half coefficient, positive normalization suppressed, and write F=9J₅−J₃ in the original undivided Dirichlet normalization. For real c=cosθ≥0 and midpoint skew φ, put the rear subdivided pin at −1 before rotating by −φ. Then the right-interior finite parts jointly extend holomorphically to the polydisk |c|,|φ|<1/128 about (0,0), with |F|<10^9. In particular F<0 whenever 0≤c≤2^−44 and |φ|≤2^−44 on the real branch. Along fixed aspect φ=qθ it suffices to take |q|≤2^−45 for this endpoint segment. This is not a quantitative aspect bound for the entire ray.

## Exact Cartesian chart and fixed splits

After rotation the direct pins are e^{±iθ}, rear pin −cosφ+i sinφ. Write d=√(1−c²), D₀=c+cosφ, r=(c−X)/D₀, S=1−r, h=r sinφ, B=d S. The two vertical endpoints at fixed X are h±B; original weighted Dirichlet density in Cartesian variables is
(c−X)^−1/2 W(c,φ,X,Y),   W=[B²−(Y−h)²]^1/2/[4d²√D₀].
Here X varies from −cosφ to c, and the two square-root branches are inherited from real interiors. This formula follows from the affine shares t_rear=r, t_++t_−=S, t_+−t_−=(Y−h)/d and Jacobian 1/(2dD₀). The radial kernel is (X²+Y²)^−R. Fubini applies initially in the absolute-convergence range and fixes the subsequent radial finite part.

Use the fixed horizontal split X=−a_x, a_x=1/16; use Taylor radius b_x=1/8 in the local piece, and split Y=±a_y with a_y=1/4 and Taylor radius b_y=1/2. On |c|,|φ|≤1/128, the elementary series bounds |cosφ−1|<.00004, |sinφ|<.008, |d−1|<.00004 imply |D₀−1|<.008. For |X|≤b_x, |h±B∓1|<.137. Thus W is bounded by 2 and holomorphic on |Y|≤b_y, using square roots of B±(Y−h), which stay in a common right half-plane.

In each outer vertical tail, parameterize Y from ±a_y to h±B by a straight affine parameter t∈[0,1]. Then ±Re Y≥.25+.613t and |ImY|≤.137t, so Re(X²+Y²)≥3/64. One square-root endpoint factor has the form √(1−t) times a bounded analytic factor, so these tails define holomorphic functions of X,c,φ, with complete magnitude <10^4 for each R=s+1/2, s=1,2. In particular, no moving real Y cutoff is needed.

## Central vertical reduction

Expand W in its even Y terms W_j Y^(2j), since the central interval and kernel are even; |W_j|≤2·4^j. Start, for each monomial, from its unrestricted vertical beta integral
|X|^(2j+1−2R) B(j+1/2,R−j−1/2)
and subtract the exterior tails at |Y|>a_y. The latter have the meromorphic binomial series
2 Σ_(n≥0) [(-1)^n(R)_n/n!] X^(2n) a_y^(2j+1−2R−2n)/(2R+2n−2j−1).
Both formulas initially agree in their common strip and extend meromorphically in R. At R=s+1/2, terms j<s give the finitely many powers |X|^(−2s+2j). If j≥s put m=j−s. The single n=m tail pole cancels its beta residue C=(-1)^m(s+1/2)_m/m!; the surviving term is
C X^(2m)[H_m−γ−ψ(j+1/2)+2 log a_y−2 log|X|].
Here H_m is the harmonic number and ψ is the logarithmic derivative of Γ. This expression follows by expanding Γ(−m+δ) and the n=m binomial factor at δ=R−s−1/2=0; the two logarithms are from |X|^(−2δ) and a_y^(−2δ). No negative-power logarithm survives.

For absolute convergence and explicit bounds: |(s+1/2)_n/n!|≤(n+1)^2, |X|²/a_y²≤1/4, and a_y²/b_y²=1/4. The nonresonant tail double series is therefore bounded, uniformly in X,c,φ, by 2 a_y^(−2s) (Σ4^−j)(Σ(n+1)^2 4^−n)<2100. The resonant regular and logarithmic coefficients are bounded by summing 2·4^s·16^−m(m+1)^2(2m+10) and 4·4^s·16^−m(m+1)^2, respectively; each is below 1000. The first estimate uses the elementary half-integer ψ formula and |log a_y|<2. Thus the vertical result consists of coefficients of the finitely many |X|^(−2s+2j) bounded by 4·4^j, an analytic coefficient bounded by 10^5, and log|X| times an analytic coefficient bounded by 1000. All coefficient functions are holomorphic on the whole X disk. The locally normally convergent generic-R construction after pairing the simple poles also identifies this specialization with the original radial prescription: the two-sided powers at the target R have even exponents, not poles of the |X|^z distribution. At the endpoint the extra one-sided half weight produces half-integer exponents, which are likewise regular. Thus the argument does not equate arbitrary products of distributions.

## Horizontal transfer and exterior bound

Integrate each of those analytic coefficient functions against (c−X)^−1/2 on [−a_x,c]. For its X^k Taylor monomials use the unrestricted beta formula from the symmetric endpoint theorem:
c^(z+k+1/2) B(z+k+1,1/2)(1−sec πz).
Its value vanishes for the negative even exponents and its value and z derivative vanish at zero. Hence only the fixed analytic tail from X<−a_x remains, with geometric ratio |c|/a_x≤1/8 and Taylor summation ratio a_x/b_x=1/2. At exponent z its coefficient after Taylor in c has bound 2 a_x^(z+k+1/2)/(1−|c|/a_x); its z derivative at zero has bound (2|log a_x|+4)a_x^(k+1/2)/(1−|c|/a_x). This supplies the holomorphic local continuation and gives bound <5·10^5 for either J_s local piece.

For X from −cosφ to −a_x, parameterize X=−a_x−t(cosφ−a_x), Y=h+B u, t∈[0,1], u∈[−1,1]. Then S=(1−t)(cosφ−a_x)/D₀ differs from (1−t)(1−a_x) by <.008, |Im X|<.00004, and |Im Y|<.017. Thus Re(X²+Y²)>.003 and Re(c−X)>1/20. The endpoint Jacobian brings the fixed semicircle √(1−u²), and all remaining affine factors are bounded. For example |B|<1.02, |D₀|>.992, |d|>.999 and |cosφ−a_x|<1. For this magnitude, use x=−Re X≥1/16 as the outer real coordinate. Since |Im X|<.00004 and |Im Y|<.017, Re(X²+Y²)≥.925 x²; Re(c−X)≥.875x. Combining the two affine Jacobians and the displayed W gives a total prefactor at most .57 after the length-two u integration (|d|>.999 and |D₀|>.992). Thus the worst bound is ≤.57·.925^(−7/2)·.875^(−1/2)∫_(1/16)^1 x^(−15/2) dx <10^7. These enclosures also prove holomorphy in the parameter polydisk. Therefore |F|<10^9 is conservative.

## Quantified negative transfer and scope

The independent exact boundary interval gives F(0,0)<−3/100 in this original normalization. The bivariate Cauchy series on radius 1/128 implies |F(c,φ)−F(0,0)|≤10^9[(1−t)^−2−1] with t=max(|c|,|φ|)/(1/128). At |c|,|φ|≤2^−44, t≤2^−37 and this is <3·10^9/2^37<3/100. Hence negativity follows. The aspect statement uses |φ|=|q|θ<2|q|.

The constants are intentionally not practical. To turn them into a quantitative whole-ray aspect bound one still needs explicit angular derivative/remainder margins on the intervening compact region, and a separately quantified two-parameter thin-end leading remainder. No assumption about these missing uniform constants is made here.
