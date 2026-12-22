# The second N4 symmetric root also has first physical ε^3/2

For the actual ordered signed N4 symmetric triangle e^(±iθ) and rear subdivided pin −1, let c=cosθ. The original normalized analytic coefficients obey
A₀=Γ(3/2)(9J₅−J₃)/4, A₁=Γ(3/2)(−75J₇+66J₅−3J₃)/8.
The group measure π/8 is positive and divided out below. An exact directed certificate now brackets an actual second A₀ zero in [.145,.146] and proves A₁ strictly negative on that entire closed interval. This is independent of the first root near .9015. Hence at every A₀ zero in the new bracket the physical first half-power is ε^3/2. No shape-root uniqueness, regularity, or no-double result outside this bracket is inferred.

Use the global Taylor-subtracted ordinary integral and exact semicircle distribution corrections in [the original signed finite-part certificate](N4_ACTUAL_THREE_HALVES_BRANCH.md). Its radial exponent index is s=1,2,3, with kernel H_s(z)=₂F₁(3/2−s,1/2;2;z). The present checker strengthens the hypergeometric evaluation and quadrature so the near-open-antipodal cancellations can be controlled.

## Exact near-one kernel evaluation

For w=1−z≤2/5, Gauss's zero-balanced continuation formula gives
H₁′(1−w)=π^−1 Σ q_n w^n (d_n−log w), q_n=((3/2)_n/n!)², d₀=4 log 2−4, d_(n+1)−d_n=2/[(n+1)(2n+3)].
It follows, for instance, by letting the exponent difference tend to zero in Gauss's two local connection terms and combining the opposite simple gamma poles. Integrate termwise from H₁(1)=4/π: H₁(1−w)=π^−1[4−Σ q_n w^(n+1)/(n+1)(d_n−log w+1/(n+1))]. The two standard contiguous identities used are
H₂=[(3−z)H₁+2z(1−z)H₁′]/3,
H₃=(2/5)[(3−z)H₂+(z−1)H₁/2].
They can also be checked by comparing Taylor coefficients at z=0. The code evaluates scalar endpoints because the H_s monotonicities follow directly from their semicircle integrals. At z=1 use the exact limiting expressions. Intersect every interval argument with the exact [0,1] range.

Dyadic endpoint w>0 is at least 2^−96. The bound q_n≤2(n+1) follows from q_n=(2n+1)²[binom(2n,n)/4^n]² and the central-binomial square bound 1/(3n+1). Since −2<d_n<0, the tails from n=48 onward are <10^−13 both for the derivative series before dividing by π and for the integrated series (geometric ratio bound <1/2 at w≤2/5 and −log w<96). Machin arctangent series bounds π. For log w use binary reduction to [1/2,1] and the atanh series; every atanh argument has modulus ≤1/3, so 48 terms with absolute error 10^−34 suffice (also for Machin, whose arguments are smaller). For z<3/5 use the direct 56-term hypergeometric series as before.

## High-order rational quadrature with complex majorants

The inner segment x=cu, 0≤u≤1/2, uses the exact normalized Taylor subtraction with 32 even terms and its Cauchy tail at |u|=3/4. The first t=2u interval [0,2^−10] is enclosed directly. On each dyadic t ring [a,2a] up to 1 use sixteen equal panels, with complex analytic disk radius t_mid/4 per panel. Middle and far segments retain the substitutions x=c(1−u²), u=t/√2, and w=1/x=t/c, respectively. Each has 128 equal panels; analytic disk radii are 1/16 and 1/20 respectively. On every panel integrate the degree-16 polynomial interpolant at the 17 explicit rational Chebyshev-like nodes. Their exact Lagrange-integral weights are computed in the replay, with nonnegativity and sum one checked algebraically. For an analytic bound M on a disk of radius R about the panel midpoint, the local average quadrature error is ≤2M(h/(2R))^17/(1−h/(2R)) (subtract the degree-16 Taylor polynomial). Thus the code's total additive errors, including outer factor two in J, are conservatively 8M times the corresponding ratio powers.

For a direct audit of the disk majorants, use the semicircle integral kernel in the form
H_s(d²/(x²+d²))/√(x²+d²)=(x²+d²)^(1−s) E[(x²+d²(1−u²))^(s−3/2)],
and similarly on the far segment replace x²+d² by 1+d²w². For real point c∈[.145,.146], inner disks keep |x/c|≤5/8 and Re x²≥0. The normalized Taylor quotient is bounded by 8(4/3)^(2s)/(1−(5/6)^2), g(c)<6, c^−2s<8^6, same kernel bound <3, and Jacobian c/2; this gives M<10^9. In middle disks, Re(1−t²/2)>.43 and |Im(1−t²/2)|<.07, so Re x²>0, |x|>1/16; the endpoint square root g(c−x) has already been canceled by its Jacobian. Bound g(c+x)<7, transformed g(c−x) part <5 before the elementary factors, Taylor subtraction polynomial <500, Jacobian c√2<.24 and kernel <3: M<10^13. In far disks |Im w|≤.05/.145, so Re(1+d²w²)>.87, Re(1+t)>.95 and Re(1+(1+c)t/c)>.60; |w|<8. Their finite-power factors are bounded directly, again with M<10^13. These guarantees do not use observed convergence.

## Analytic interpolation in c and exact receipt

For the whole compact interval [.145,.146], use nine rational Chebyshev-like nodes in the normalized c-coordinate. The replay computes an exact Lebesgue-function bound by interval Lagrange products on 1024 subcells, giving Λ≤183057816744484070510710528737/2^96<2.32. Analyticity and the following global magnitude bound on the *complex c disk* justify interpolating the actual finite part rather than only its samples. On |c−.1455|≤.02, one has Re c>1/8, |c|<1/6, Re c²>.015, Re d²>35/36 and |d²|<37/36. With real integration t and the same transformed integral formulas, the three integrands are jointly holomorphic: Re x²≥0 in the first two segments, and Re(d²w²)=t²(Re c^−2−1)≥0 on the last. Inner uses |u|≤1/2 in the Taylor quotient (bound <81) and gives absolute integrand bound 4·10^7. Middle uses |x|≥1/16, Taylor polynomial <456, kernel <3 and Jacobian <.24, giving <5·10^9. Far uses |w|≤8, g term <1.2·10^5, subtraction polynomial <9.4·10^6, kernel <600 by the displayed expectation form, and reciprocal c <8, giving <5·10^10. The explicit finite-part correction is <10^7 for each s. Thus each divided J magnitude <1.11·10^11 and the combined A₁ bracket has magnitude <2·10^13 on this disk. All analytic integrands are uniformly dominated there; this explicit holomorphic continuation agrees with the actual real finite part.

The degree-eight Taylor remainder on the real sample interval about its center is bounded by E=(2·10^13)(1/40)^9/(1−1/40). Consequently the degree-eight interpolation error is at most (1+Λ)E, because interpolation reproduces the Taylor truncation. On the nine nodes the exact A₁ bracket deviates from the constant −12/5 by at most 3842468713502417276229520579/2^96. Use Λ times that deviation and then add the interpolation error. The resulting global upper numerator is −160745580012954229633098971289 over 2^96, strictly negative.

The two A₀ endpoint enclosures at c=.145,.146 have dyadic numerators [−30765117095113427239736411,−5288739292057367710684184] and [31211854507291015973626866,56680522055376712261555114], respectively. The strict signs force an actual zero and the certified A₁ sign proves the stated next half-power. The direct chord is nonzero throughout.

## Literal standalone exact checker

ASCII with LF and one final LF, 11295 bytes, SHA-256 `6580055aff736bd40674a051adef844d138ddf442fe17ac8b1f818505a9e63c1`. Runtime is minutes in the bounded JavaScript isolate; all acceptance tests use BigInt dyadic intervals, never float output.


Run `node check-n4-second-actual-three-halves.cjs` for the exact endpoint and whole-bracket test. Independent cold replay passed all nine c-node guards and the analytic remainder combination.
