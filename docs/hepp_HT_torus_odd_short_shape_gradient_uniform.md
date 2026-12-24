# Uniform short-circle shape gradient from the inversion-paired lattice

Let δ_Q=√det Q and D_Q=δ_Q T_Q/ρ⁴ in the established torus normalization. On every compact positive-definite Gram family, there is a uniform constant (depending on lower/upper eigenvalue bounds) such that for 0<ρ≤1/8,
D_Q/ρ² = C_* + O(ρ² log(2/ρ)),   ∂_Q(D_Q/ρ²)[H] = O(‖H‖ρ² log(2/ρ)),
where H is any real symmetric variation and the explicit positive, shape-independent coefficient is
C_* = π∑_{m≥1}m²∫₀^∞ s ds / [(s+m²)^3(s+(m−1)²)(s+(m+1)²)].
In particular ∂_Q(T_Q/ρ⁶)[H] = −(C_*/(2δ_Q)) tr(Q⁻¹H) + O(‖H‖ρ² log(2/ρ)). The errors are uniform gradients, not deductions from differentiating a pointwise big-O bound. This does not assert a sharper log-free coefficient or a new positive radius threshold.

Proof. Put w=ρl, d=(1,−1), a=(1,1), b=(0,1), J=q_Q(w)+m², and J_±=q_Q(w)+(m±1)². Pair inversion while retaining all w (factor 1/2). The exact scaled integrand in T_Q/ρ⁶=ρ²∑_{m,l} f_{m,ρ}(ρl) is
f_{m,ρ}(w)=−2m²(d·w)[(J+ρ²q(a))⟨w,b⟩_Q+(J+ρ²q(b))⟨w,a⟩_Q] / [J_- J_+ ∏_{i=a,b}((J+ρ²q(i))²−4ρ²⟨w,i⟩_Q²)].
The omitted spatial origin is assigned zero throughout. For ρ=0 and w≠0 this becomes
f_{m,0}(w)=−2m²(d·w)⟨w,a+b⟩_Q/(J³J_-J_+).
All four individual shifted masses are comparable to J uniformly for ρ≤1/8: the triangle inequality controls |w| by |w±ρi|+ρ|i|, and m≥1. Their product compared with J⁴ differs by O(ρ²/J), as is immediate from the displayed paired quadratic factors (⟨w,i⟩²≤q(w)q(i)). Consequently the integrand error and its first Gram derivative are pointwise bounded by Cρ² m² |w|²/(J⁴J_-J_+), with a factor ‖H‖ for the derivative. For m=1 the quotient |w|²/J_- is bounded and J_+≳J, giving ≤Cρ²(1+|w|²)^−5; m≥2 gives ≤Cρ² m² J^−5 using |w|²≤CJ. Their weighted lattice sums are bounded by Cρ²∑m^−6, by square shell counting, also for one Gram derivative.

It remains to compare ρ²∑_l f_{m,0}(ρl) to its integral (and do the same after one Gram derivative). When m≥2 the function and its derivative are smooth, and their second spatial derivatives are bounded by C m² J^−5, again by differentiating the rational expression and using J_±≍J. Taylor on midpoint square cells of side ρ has zero linear term; the second-derivative envelope gives a summed quadrature error ≤Cρ² m^−6. For m=1 the functions are bounded on |w|≤1 and their second spatial derivatives are bounded by C/|w|² there, since the only singular quotient is a quadratic numerator divided by q_Q(w); differentiation in Q preserves degree zero of that quotient. Far from zero the second derivatives are integrable with polynomial decay, uniformly in Q. The cells within distance 2ρ cost O(ρ²) by boundedness, and the remainder of the unit disk costs O(ρ² log(2/ρ)) by the sum of the second-derivative envelope. This establishes the lattice/integral comparison in C¹ shape norm.

Finally change variables x=Q^{1/2}w in the continuum integrals. Angular integration replaces (d·w)⟨w,a+b⟩_Q by |x|² d·(a+b)/2=−|x|²/2; δ_Q cancels the Jacobian. The continuum coefficient above follows using d²x=π ds after angular averaging and s=|x|². Its shape derivative is therefore exactly zero, and dominated integrability of the same Q derivatives just proved legitimizes differentiating under both integral and sums.
