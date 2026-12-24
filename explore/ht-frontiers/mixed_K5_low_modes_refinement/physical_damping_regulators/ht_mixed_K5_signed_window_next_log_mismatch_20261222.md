# The explicit signed matching window fails at the next ordinary log

Let Δ denote actual 3243333342 minus centered 3333333333, both
in the SAME physical J/4 normalization, and C=3π^(5/2)/224.
Under Abel damping the already proved first log in Δ is
 (7C/2970) t⁶ log(1/t).
For the exact native signed enhancement that matches both ordinary
and mixed individual first logs, ψ(s)=−a^-4 1_[0,a](s) with a=21/32,
the corresponding retained difference first log is instead
 (441/1024)(7C/2970) δ⁶ log(1/δ).
Thus this specific signed native window is not equivalent to the
Abel regulator through the next ordinary log. This is not a no-go
for all possible signed profiles.

## Exact native difference coefficient

The original two ordinary traces in the same shape chart differ
mode by mode by the even true tilt factor cosh(s_u−s_x)−1.
The native perimeter profile is invariant under x/u exchange,
so this remains the precise difference factor for the native
cutoff. Fix x as normal root, take y=Exp_x(δY), u=Exp_x(δU),
and restrict T=P+Q+D≤1, up to the uniform O(δ²)-width perimeter
band of the prior hard cutoff proof. Along a unit geodesic the
axial Fermi coordinate s has bounded first and second derivatives
(it is half the difference of two log-Poisson functions).
Uniformly in the full root, on this tangent ball,
 cosh(s_u−s_x)−1 = δ² (grad s(x)·U)²/2 + O(δ³).
The ordinary physical angular factor is −log(1−exp(−L))
 = log(1/δ)−log T+O(δ). The exact root star is integrable,
the squared tilt is uniformly O(δ²), and the true profile ratio
and Jacobian corrections are 1+O(δ). The perimeter band therefore
does not change the δ⁶ log coefficient. The integrals of the
additional log T are finite by tangent homogeneity.

The root average of |grad s|² is 2/3, from the exact prior
star computation. Tangent rotation averages
 (grad s·U)²/2 to |grad s|² |U|²/4.
Since ∫exp(−T)|U|² / ∫exp(−T)=28/11, homogeneity of the same
tangent cone gives
 (∫_(T≤1)|U|²)/(∫_(T≤1)1)=(28/11) Γ(5)/Γ(7)=14/165.
The tilt therefore multiplies the individual native leading log
coefficient C/6 by (2/3)/4 times 14/165, i.e. 7/495.
Consequently the hard omitted DELTA mass is
 (7C/2970) δ⁶ log(1/δ)+O(δ⁶).
This derivation respects the exact native support and all ideal root
points, rather than subtracting two unknown higher-order remainders.

For ψ=−a^-4 1_[0,a], the retained delta equals its undamped value
plus a^-4 times the hard omitted delta mass at radius aδ. Its log
coefficient is thus multiplied by a²=441/1024, proving the mismatch.
More generally the Stieltjes BV argument gives factor −6 μ6 for
this log, so equality with Abel would require μ6=−1/6 in addition
to μ4=−1/4 and μ5=−21/160. The specific window fails that moment;
we do not claim the three-moment system is impossible for other
signed profiles.

## A minimum support radius for any purely enhancing profile

Keep the same parameters and normalizations. If a nonzero bounded profile is purely enhancing (ψ≤0) and matches all three of these logarithmic coefficients, normalize the positive measure dν(s)=(-ψ(s))s^3 ds / (-μ4). Then Eν[s]=μ5/μ4=21/40 and Eν[s²]=μ6/μ4=2/3. If the profile is supported in [0,R], s²≤Rs. In fact the integrating inequality is strict for an absolutely continuous measure giving positive mass in (0,R), as here. It follows that R>80/63. In particular no purely enhancing window contained in the unit native perimeter ball can match the three coefficients. This bound does not exclude profiles that change sign, larger support, or reparametrizations of the common external cutoff variable.
