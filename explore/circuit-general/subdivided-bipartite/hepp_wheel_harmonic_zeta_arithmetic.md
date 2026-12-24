# Wheel periods from a single Gegenbauer mode: ordinary zeta arithmetic bounds

For a positive strictly projectively convergent wheel W_m at half-integral q>1, assume all raw rim Schwinger exponents a_e are positive integers. Here m is also the cycle rank. Allow half-integral spoke exponents. The original scalar period has an exact expression in a finite rational linear span of 1, log 2 and ordinary zeta values ζ(k), k≥2, times its explicit Gamma prefactor. In the one-half-spoke case relevant to the outstanding actual six-loop W5 finite source difference, the prefactor is a rational multiple of pi^((m−1)/2). No nested multiple-zeta values or elliptic periods are needed in this representation of the **whole scalar period**, even though its partial integration can genuinely be elliptic. The reflection argument below removes all odd zeta values and log 2 throughout this wheel family. It does not extend that conclusion to general graph topologies or give an irrationality result.

## Exact position representation and the angular mode

Put β_e=q−a_e and λ=q−1. Write U(t)=product_e t_e det L(1/t), where L is grounded graph Laplacian. Apply the projective inverse-time change; the new powers are β_e and ∑β_e=q(V−1). Use the Gaussian integral for det L^(−q), hub fixed at 0. Fix one rim vertex p at a unit vector as follows: integrate its angular direction using rotational invariance, let its radius be R, and rescale all other positions by R. Gaussian scaling uses R² as the common scale of the inverse Schwinger times. Since ∑β_e=q(V−1), all inverse times can then be integrated separately, yielding the exact identity

    scalar period = [product_e Γ(β_e)/Γ(q)] integral ∏_"unanchored rim vertices" (d^(2q)z_i/π^q) ∏_e |z_i−z_j|^(−2β_e).

The radial measure at each variable rim vertex is (2/Γ(q)) r_i^(2q−1) dr_i times probability angular sphere. Thus outside the angular/radial rational sum the Gamma factor is [product_e Γ(β_e)]·2^(m−1)/Γ(q)^m. In the one-half-spoke case, 2m−1 β_e are half integral and the remaining one integral, leaving precisely pi^((m−1)/2) times a rational.

On rim link e put t=r_</r_>, ξ=ω_i·ω_j. Its angular kernel is r_>^(−2β_e) times (1−2tξ+t²)^(−β_e). Since a_e is an integer, k_e=a_e−1 is nonnegative integer and β_e=λ−k_e. Multiply the standard Gegenbauer generator ∑_(l≥0) C_l^λ(ξ)t^l by the finite polynomial (1−2tξ+t²)^k_e. The three-term recurrence for ξ C_l^λ then gives the coefficient of C_n^λ as

    B_(e,n)(t) = t^n ∑_(j=0)^(k_e) b_(e,n,j) t^(2j).

Above finitely many low n, b_(e,n,j) is rational in n with poles only in half-integers/integers: each recurrence denominator is l+λ at an integer shift l of n. For the finitely many low modes use l≥0 explicitly, which gives exact rational coefficients by the same recurrence. Each B_(e,n)(t) is nonnegative for real 0≤t<1: the positive Laplace representation in exp(c ξ) for β_e>0 makes this a positive-definite spherical convolution kernel, and the coefficient is a positive harmonic-eigenspace multiplier. Tonelli is therefore legitimate for the angular modes on the full positive scalar integral.

Apply spherical orthogonality

    integral C_n^λ(ω_i·u) C_l^λ(u·ω_j) dσ(u)
       = delta_(nl) λ/(n+λ) C_n^λ(ω_i·ω_j).

The full rim angular integral is a **single** sum over n with factor C_n^λ(1)[λ/(n+λ)]^(m−1) and the product of the B_(e,n)(t_e). The factor C_n^λ(1)=(2λ)_n/n! is polynomial in n because 2λ=2q−2 is a positive integer. There are no nested angular sums.

## Exact radial recursion and its pole set

In logarithmic radial coordinates l_i=log r_i, each variable vertex contributes exp(2a_i l_i) from its spoke and radial measure. For an individual mode term with shift s_e=2j_e, rim link e contributes

    exp[−2β_e max(l_i,l_j) − (n+s_e)|l_i−l_j|].

Fix signs of the unanchored l_i and use x_i=|l_i|≥0. Opposite-sign adjacent variables interact only additively, so their radial integral factors into same-sign contiguous intervals on the rim path cut at p. Within any same-sign interval S, translate all x_i by their common minimum x and partition by its unique minimizing vertex j. The integrand picks up exp(−Dσ(S)x) independently of interior ordering; the failure set with nonunique minimum has measure zero. The remaining variables split into two independent smaller intervals, with x_j=0. Therefore, using I(empty)=1,

    Iσ([l,r]) = [sum_(j=l)^r Iσ([l,j−1]) Iσ([j+1,r])] / Dσ([l,r]).

For boundary rim edges e_L,e_R of S the common damping factors are

    D_−(S) = 2n+s_(e_L)+s_(e_R) +2∑_(i∈S) a_i −2∑_(e⊂S rim) β_e,
    D_+(S) = 2n+s_(e_L)+s_(e_R) −2∑_(i∈S) a_i +2∑_(e touching S rim) β_e.

Every interval crosses exactly two rim edges. Thus the only radial denominator slope in n is 2, with integer intercept. No rational shifts with denominators greater than two appear. The positive-mode radial integral is finite by Tonelli and projective convergence. In each comparison chamber, take the translated connected interval along its indicator ray. Its leading shift exponent is the sum of the minimal surviving crossing shifts in the two B polynomials. If the resulting damping were nonpositive, an open tube about the ray would give divergence; the other link coefficients remain nonzero at generic fixed ratios by positive angular coefficients. All larger shifts only improve damping. This justifies separately integrating every nonzero finite mode monomial after collection, rather than making a formal split of a divergent radial integral.

For efficient evaluation, one need not expand all shift vectors. Store Iσ([l,r];u,v) indexed only by its two boundary shifts. In the minimum recursion, sum the internal left/right exposed-edge shifts with their b coefficients at the split. The denominator depends only on u,v as displayed. A second chain dynamic sums maximal sign runs (next run takes opposite sign) while sharing the boundary shift between neighboring runs and inserting its b coefficient once. This realizes the whole R(n) in a finite interval transfer without topology search or a regulator.

## Exact arithmetic consequence

The whole rational tail R(n) after finitely many low modes has poles in (1/2)Z only. It is summable, so its polynomial part vanishes and total simple residue at infinity is zero. Partial fractions yield finite sums of rational shifts of ordinary ζ(k); half-integral shifts reduce to (2^k−1)ζ(k) plus a finite rational sum. For the conditionally combined simple-pole terms the only extra constant is log 2 (integer versus half-integer harmonic progressions). No other rational shift, nested angular sum, or elliptic special function is needed. This proves an arithmetic description of every one-half-spoke W5 boundary master in the actual signed physical problem and hence of its full weighted graph once the remaining rational coefficients have been assembled. It is compatible with, but substantially sharper than, the independent cut-chain Gamma/Laurent recurrence.


## Reflection theorem: all odd zeta and log 2 cancel at odd dimension

This strengthens the preceding containment to the explicit Gamma factor times a rational polynomial in pi squared for every such convergent wheel at odd dimension. Let n' = −n−2λ. As a rational identity in the high-mode formula,

    b_(k,j)(n') = b_(k,k−j)(n).

Indeed the recurrence is
    b_(k+1,j)(n) = b_(k,j)(n) + b_(k,j−1)(n)
                  − [n/(n+λ−1)] b_(k,j)(n−1)
                  − [(n+2λ)/(n+λ+1)] b_(k,j−1)(n+1).
The two ratios exchange under n↔n', and the shifts n±1 exchange, proving the identity by induction. This is a formal reflection of the rational tail, not an analytic assertion about negative harmonic indices. Reflecting n and reversing each Laurent shift s=2j replaces ν=n+s by ν'=−ν−2β. The edge exponent consequently obeys
    −2β max(l_i,l_j) − ν'|l_i−l_j|
       = −[−2β max(−l_i,−l_j) − ν|l_i−l_j|].
The same is true of the spoke exponents. Thus swapping the signs of all log radii changes every linear damping denominator in the minimum recursion by a minus under reflected mode, and there are precisely m−1 such denominators after whole recursion. The radial sum picks up (−1)^(m−1). The harmonic factor (λ/(n+λ))^(m−1) picks up the same sign. The remaining polynomial C_n^λ(1)=product_(j=1)^(2λ−1)(n+j)/(2λ−1)! is reflection-even because 2λ is odd. Therefore the complete rational mode function is an even rational function of x=n+λ.

The rational tail can be started at any integer N past every pole and every finite-mode recurrence exception; the finitely many preceding modes are evaluated directly with the nonnegative Gegenbauer generator, not by evaluating a singular continued expression. Such N exists because there are finitely many poles. In the variable x, all poles are in (1/2)Z. At x=0 only even pole orders occur. At opposite nonzero poles a and −a, the coefficients of order j differ by (−1)^j. The two Hurwitz summation starts are N+λ−a and N+λ+a, which differ by 2a∈Z. For odd j their opposite-weight progression sums therefore telescope to a **finite rational sum**; for j=1 the same telescoping cancels log 2 without leaving any divergent harmonic component. For even j the paired progression sums reduce to rational + a rational coefficient times ζ(j), since both starts are integers or half-integers. Because the tail is summable, there is no remaining polynomial part. This proves the exact cancellation of all odd ζ and log 2 at odd dimension without assumptions about arithmetic independence of constants. It is stronger than empirical absence of odd Γ-expansion channels.

Disk convergence details: for 0≤t<1 the Gegenbauer generator and its finite polynomial multiples converge absolutely and uniformly on ξ∈[−1,1]; the harmonic addition theorem implies |C_l^λ(ξ)|≤C_l^λ(1), and the latter grows polynomially. Fixed-radius angular integration and mode diagonalization are therefore legitimate whenever adjacent radii are distinct, which holds off a radial measure-zero set. The zonal Laplace representation in exp(c ξ) makes each mode coefficient nonnegative for positive β, so summing normalized angular modes over the radial domain commutes with integration by Tonelli, relying only on original strict convergence. After collecting each finite mode polynomial, its lowest surviving shift at each rim is positive-coefficient. On any order cone every candidate divergent extreme ray is a connected upper-filter indicator: level sets decompose any cone vector into upper filters, a disconnected filter splits into connected components, and a connected filter is extreme because monotonicity forces both parts of any nonnegative decomposition to be constant along its connected edges. Along a ray where the lowest surviving crossing shifts failed to damp, the integrand would fail in an open transverse tube (noncrossing terms remain positive at generic finite ratios), contradicting convergence. Larger shifts only increase damping. This justifies termwise finite radial computations, including at low n after zero coefficients are removed.

## Application to the exact original six-loop signed W5 graph

This is the same original graph with ordered edges (01,02,03,04,05,12,23,34,45,56,61,07,73) and asymmetric source (−3,2,0,1,−2,0,1,1) as in hepp_w5_angular_coalescence.md. Its positive-domain ordinal Stokes reduction in [the global Stokes calculation](hepp_w5_global_boundary.md) is

    original K = −(353207/102060) π³ + (2047/6048) π⁵ + Q_56 − Q_61.

In both W5 terms the cycle-loop pole is q=17/2, the retained axis 03 has a half-integral exponent, and the other nine edges, including all five rims, have integral exponents. After contracting 56 the W5 source on vertices 0,…,5 is (−2−p,2,0,1+p,−2,1); after contracting 61 it is (−2−p,3,0,1+p,−2,0). Each Q carries the same uniform average p∈[0,1] and positive ear beta π/2; the source dependence before that average has degree at most five and rational coefficients from the exact covariance/current reduction. There is no further fractional arithmetic from the source or fraction averaging. Thus both original W5 terms, and the whole original fully integrated asymmetric kernel, belong to pi³ Q[pi²]. This is a rigorous arithmetic containment despite the genuine elliptic relative azimuth surviving the **same physical Wick sum** at a partial integration step. The rational coefficients of the W5 finite difference have not all been assembled. The result says neither that the full asymmetric amplitude vanishes nor that odd ζ never occurs in other graph families.


## Standalone exact replay and independent normalization controls

The [standalone replay](hepp_wheel_harmonic_zeta_arithmetic.py) uses pinned `halfq` and `gutil` from `../cores` (add to `PYTHONPATH`) and Python/SymPy. Default cold replay: small-integer shift Gegenbauer reflection identities at three half-integral λ; exhaustive connected-upper-filter components and their two rim crossings for all directed path orders through length six; exact partial fractions and harmonic sums in W5 and W7; and exact full R(n) reflection for both controls. Representative q=7/2 W5 with spokes (3,3,1/2,3,3) and all rim powers 1 has mode

    R(n)=21875/[192(2n+1)(2n+3)(2n+7)(2n+9)]

and yields exactly (32/135) π². A q=7/2 W7 with spokes (3,3,1/2,3,3,3,2), rim powers all 1, gives (3808/405)π³−(128/135)π⁵. These agree with the independent cut-chain Gamma controls (the default harmonic replay exits 0, about seven seconds here). The optional `--physical-control` targets the strict q=17/2 scalar master independently computed via both cut-chain routes. The replay finds all rational poles of the collected R(n), verifies they are integer/half integer and starts the tail beyond the last pole and low-mode exceptions; earlier modes use explicit finite coefficients.

Standard generator and recurrence identities: [NIST DLMF §18.12](https://dlmf.nist.gov/18.12) and [§18.9](https://dlmf.nist.gov/18.9). The normalization, exact radial interval recursion, reflected-mode parity and application to the original physical Wick sum are derived here rather than assumed from a general special-function citation.


## Uniform weight bound for the actual W5 family (including ordinary words)

The mode transfer coefficient has an exact closed form. With x=n+λ and 0≤j≤k,

    b_(k,j)(n) = x (λ−k)_(k+1) (−1)^j binom(k,j)
                 / [λ (x+j−k)_(k+1)].

For k=0 this is 1. To prove the formula from the recurrence, write the neighboring denominators as D0=(x+j−k)_(k+1) and D1=(x+j−k−1)_(k+1), and clear their common D=(x+j−k−1)_(k+2). After factoring (−1)^j(λ−k)_(k+1)/λ, the coefficients multiplying binom(k,j) and binom(k,j−1) are respectively

    (λ−k−1)x + λj,
    (λ−k−1)x + λ(j−k−1).

The extra λ terms cancel by j binom(k,j)=(k+1−j)binom(k,j−1), leaving the k+1 expression. This argument is in the high-mode rational regime; low modes retain the direct generating rule. Every rim mode factor therefore has at most simple poles, at integer x; it is regular at x=0 because its denominator contains exactly one x and the numerator contains x.

Anchor the unique half-integral spoke (or any spoke if all are integral), so every unanchored spoke power a_i is integral. In odd dimension, for an interval S of length ℓ, the damping denominator 2x+c has c≡ℓ mod 2: 2λ and each 2β_rim are odd, the shifts s are even, and the spoke terms 2a_i are even. The internal/crossing counts in D_− and D_+ give ℓ−1 and ℓ+1 rim terms respectively, both establishing this parity. Integer x poles thus can only come from even-sized intervals. In the minimum recursion each denominator corresponds to one node of a binary interval-split tree. There are at most floor(d/2) even-sized nonempty intervals across the sign components, d=m−1 unanchored vertices. Indeed an even-sized interval has two children of opposite parity and an odd-sized one two children of equal parity; induction gives the bound, additive over disjoint components.

At x=0 the harmonic normalization contributes order d and the rim factors are regular, so the whole rational mode has order at most d+floor(d/2). At a nonzero integer x each of m rim factors contributes at most one, the harmonic factor is regular, and the radial order is at most floor(d/2), giving m+floor(d/2). At nonintegral half x only the radial part can have poles, of order at most d. For W5 these bounds are respectively 6,7,4. Odd-order contributions cannot generate odd ζ by the reflection pairing proof, so the largest even zeta that can occur is ζ(6). With the prefactor pi² and the ear pi/2, the full original asymmetric six-loop kernel is therefore contained in the finite four-dimensional span

    pi³ Q + pi⁵ Q + pi⁷ Q + pi⁹ Q.

This also applies to arbitrary finite **ordinary polynomial current words** and balanced rational sources on the same original graph at zero real source: such a word changes each scalar pole order by an integer without changing half-index locations or the single omitted axial Gaussian factor; the ear fractions contribute polynomial-weighted Beta/Dirichlet moments rational times the same pi/2. The singleton null-face argument is pointwise and survives multiplication by the transported word. The two all-integer W4 residual faces remain in the lower pi³/pi⁵ span by the three-terminal evaluator; the W5 faces have the above independent-of-word cutoff. Boundaries/contacts of a different type and nonzero real momenta are not covered.


### Tighter support and no low-mode exceptions with the closed coefficient

The closed b formula actually works at every integer n≥0: its base k=0 is exact, and at n=0 the one potentially negative-index recurrence term is multiplied by n=0 while the formal rational denominator is nonzero there (half-integer x and integral shifts). Induction therefore gives the physical coefficient at zero as well as at all positive integral modes. Since strict convergence gives 0<β_e=λ−k_e, the leading b_(k,0)(0) is strictly positive for every rim. The finite n=0 radial integral forces every zero-shift interval damping Dσ(S)|_(n=0)>0, by the extreme-ray open-tube argument. All larger shifts have still greater damping. Consequently each radial denominator and each rim-mode denominator has negative root as a function of n. This proves the collected rational function has no original nonnegative-integer poles, without an empirical cutoff. Together with reflection, all actual poles in x satisfy |x|<λ, on the half-grid. For physical q=17/2, λ=15/2, the full weighted rational mode is thus an even function of x with poles only at 0, ±1/2, …, ±7 and the uniform orders above. This can also be used as a finite rational reconstruction template, independent of the Schwinger word coefficients.

The exact interval recursion and closed rim coefficient have also been replayed at the physical q=17/2 pole, including a nonunit rim index. The four powers of pi above bound the space of possible values; this theorem alone does not give the complete weighted W5 difference.

## Exact finite harmonic quadrature

Set y=(n+λ)² and put D(y)=∏_(a≥0)(y−a²)^(m_a), with the half-grid pole set 0≤a<λ. At a=0 take m₀=floor([d+floor(d/2)]/2), because the rational mode is even in x; at positive integer a use m+floor(d/2), at other positive half-grid a use d=m−1. Then D(y)R(n)=P(y) is a polynomial of degree less than deg D (because the mode series is summable). Interpolate P at y_j=(j+λ)² for j=0,…,deg D−1. The mode sum is a finite exact quadrature: weight w_j is the ordinary harmonic sum of D(y_j) times the j-th Lagrange basis polynomial over D(y). Each such harmonic sum is evaluated once by partial fractions in y, then by splitting (x²−a²)^(-k) into opposite x poles. Their odd-order pieces telescope and their even-order pieces use only the explicit ζ(2), ζ(4), ζ(6), … basis. No symbolic guesswork or regulator is necessary.

The [exact harmonic quadrature replay](hepp_wheel_exact_harmonic_quadrature.py) implements this functional with exact rational arithmetic and caches it for a fixed (q,m). At physical q=17/2 and m=5, the common template has degree 80. A single actual mode evaluates by the interval dynamic with closed Gegenbauer coefficients; no symbolic partial fractions are repeated for each scalar input. The guarded replay compares four exact masters. In particular, the heavy convergent q=17/2 example with spokes (3,3,7/2,3,3) and rims (5,5,5,5,7), for which the under-precise Laurent exploration incorrectly showed zero, is

    pi² [
      5280902423512222592/44166999751875
      − (29298986534912/1011635625) ζ(2)
      − (63411934205007/954204160) ζ(4)
    ].

Its terms cancel to a small positive value, about 3.59809·10^−13. The rational functional reproduces the independent high-precision Laurent modular value 20175407 at modulus 100000007 with assigned sqrt(pi)=137 and corresponding even zeta powers, and the simpler exact controls match full Laurent arithmetic. The remaining weighted six-loop W5 combination can be evaluated by applying the **same** 80-mode functional to the actual summed mode values. The large weighted coefficient extraction is in progress and is not represented as already evaluated.

## Relation to existing wheel evaluations

[Borinsky and Schnetz, *Recursive computation of Feynman periods*, §3.9 and equation (3.9)](https://doi.org/10.1007/JHEP08(2022)291) already derive a Gegenbauer one-mode evaluation and the odd/even zeta parity for a specific dimension-dependent weighted wheel family. The parity phenomenon itself is not a novelty claim. The calculation here allows arbitrary compatible positive integral rim raw Schwinger powers at half-integral q, gives a finite pole-order bound for the one-half-spoke case, and applies it to the original signed holomorphic–topological six-loop amplitude. An ordinary-wheel period and the signed graph after summing all its Wick and Schwinger boundary terms are different objects.
