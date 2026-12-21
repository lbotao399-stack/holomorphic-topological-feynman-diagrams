# A fourth physical log rules out all purely enhancing native profiles

Normalize each carrier to J/4 without an analytic base.
Let Δ be the actual mixed orbit 1344344331 minus 2334343332.
For a hard omission L≤δ, the omitted difference has expansion

 Δ_omit(δ) = A_Δ δ⁶ − (92√π/525525) δ⁷ log(1/δ) + O(δ⁷),

where A_Δ is finite. Its retained Abel log coefficient at t⁷ is
−2√π/18375 from the already verified two mixed D coefficients.
For a compact radial BV profile ψ, integration by parts
therefore forces μ7=−143/1610 if these retained logs match.
Together with the three previous known conditions, no ψ≤0
can match all four logs, at any support radius.

## Exact hard native difference

The difference is exactly the 2334343332 physical carrier multiplied
by exp(Y_s)+exp(−Y_s)−2, with Y_s=s_u−s_y. This follows from
cosh(3t)−cosh(t)=2cosh(t)(cosh(2t)−1) with t=Y_s/2;
the perimeter cutoff is invariant under y/u exchange. In true
root normal coordinates (Y,U) scaled by δ, this multiplier is
δ²[grad s·(U−Y)]²+O(δ³), uniformly over the full root and the
bounded tangent perimeter ball. Both derivatives used here are
uniformly bounded by the Poisson-gradient and Hessian identities.
The earlier mixed beta calculation gives leading angular log
−δ(P+Q) log(1/δ)/2. Exterior pair and true-site factors differ
from their collision values by O(δ), so the indicated log coefficient
is the product of the two leading factors. The true scaled perimeter
band differs from T≤1 by O(δ²) in measure. All other remainders
are O(δ⁷) after including the δ⁴ volume. This argument treats the
difference itself and does not subtract unverified higher remainders
of two independently cutoff periods.

For the mixed root star, |grad s|²=4P0P3 gives weighted expectation
36/49: the star(9/2,9/2,3)/star(7/2,7/2,3) ratio is 9/49.
Rotation averages the square in the first paragraph to
|grad s|² D²/2, where D=|Y−U| and T=P+Q+D.
The tangent-ball normalized moment is

 E_ball[(P+Q)D²]=644/15015.

To compute it, use the tangent exp(−T) reference probability.
Let f(v)=exp(−|v|). Its Fourier transform is
2π(1+|k|²)^(-3/2), so f*f(d)=(π/4)d² K_2(d).
This inverse formula follows by the Gaussian representation of
(1+|k|²)^(-3) and the integral for K_2.
The radial probability for any side d is proportional to
d³ exp(−d) K_2(d). For λ>2, the integrals
 M(λ)=∫_0^∞ d^(λ−1) exp(−d) K_2(d) dd
have ratio M(λ+1)/M(λ)=(λ²−4)/(2λ+1).
For a quick derivation, use the K integral proportional to
d²∫_1^∞ exp(−d v)(v²−1)^(3/2)dv; Tonelli and
u=(v−1)/(v+1) leave Γ(λ+2) times a beta factor
2^(2−λ) B(5/2,λ−2), giving the stated ratio.
Thus E_exp[D²]=28/11 and E_exp[D³]=896/143.
By degree-four homogeneity, E_exp[T D²]=6 E_exp[D²],
and passing a cubic moment to the tangent unit ball multiplies
the expectation by Γ(5)/Γ(8)=1/210. This yields the displayed
ball moment. Combine the original mixed collision volume
√π/45 with the angular factor −1/2 and rotation average 18/49:
 (√π/45) (−9/49) (644/15015)=−92√π/525525.

## Moment contradiction

For any compact BV radial profile use the proven Stieltjes transfer.
The retained coefficient is +7 μ7 (92√π/525525), so equality to
−2√π/18375 imposes μ7=−143/1610. If ψ≤0, with the established
μ4=−1/4, let dν=−4ψ(s)s³ds, a probability measure. The required
moments are E[s]=21/40, E[s²]=2/3, E[s³]=286/805. But Cauchy
on s^(1/2),s^(3/2) gives E[s]E[s³]≥(E[s²])², so
E[s³]≥160/189>286/805. This contradicts even the first,
second and fourth matching constraints once normalization is fixed.
No no-go is asserted for profiles with both signs, or for damping
by an independent angular fugacity rather than native perimeter.

Replay: python3 ht_mixed_K5_four_log_enhancement_nogo_20261222.py
