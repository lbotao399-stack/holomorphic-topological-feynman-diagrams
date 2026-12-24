# Exact smaller-action Laplace density for the exceptional square's first m=1 Poisson link

At the exceptional square Q=[[2,−1],[−1,1]], consider **one** shortest axial reciprocal vector and circle mode m=1, i.e. ĝ_{1,ρ}(e/ρ) of the exact averaged kernel. Put τ=ρ/(2π). This physical Fourier link admits the exact, convergent positive-real Laplace representation
τ^(3/2)e^(1/τ) ĝ_{1,ρ}(e/ρ) = (π/120) τ^(−9/2) ∫₀∞ e^(−w/τ) mathcal F(w)dw
for sufficiently small positive τ. The density is piecewise real analytic on 0<w<1 and w>1, grows at most exponentially, and has a convergent Borel–Leroy germ mathcal F(w)=w^(7/2)Ψ_eff(w) with Ψ_eff holomorphic near zero. This constructs the natural variable τ∝ρ for a physical flat sector, rather than the ordinary perturbative Borel variable u=ρ². It does not claim sectorial summability or equality of this link alone to the combined m1+m2 correction. The next section distinguishes continuation of the initial germ from the physical density at w=1. The first two Taylor coefficients of Ψ_eff vanish by the previously computed axial saddle, so the normalized link starts at τ² as required.

## Exact Feynman and nonlinear mass variable
Use the exact first-link derivation with heavy weight z and normalized simplex variables t,q (density 2 on t,q≥0,t+q≤1), T=t²+q². The squared combined mass is M²=1+3z+ρ²[(1−z)−(1−z)² T], phase cos(2π(1−z)t), and the exact transform is π∫₀¹ (1−z)² E[(ξ/(2M))³ K₃(ξM)cos] dz, ξ=1/τ. The elementary K₃ Laplace identity gives
(ξ/(2M))³K₃(ξM)=√π ξ⁶/[64 Γ(7/2)M⁶] ∫₀∞ e^(−ξ(M+s)) s^(5/2)(2M+s)^(5/2) ds.
Set q_h=√(1+3z)−1∈[0,1], z(q_h)=((1+q_h)²−1)/3. Then M=1+q_h+ρ² a(q_h,t,q;ρ²), with a holomorphic in ρ² near zero, uniformly for the real compact simplex and q_h interval; the positive square-root branch defines it with a bounded analytic extension. Extract exp(−1/τ), and absorb exp[−ξ ρ²a]=exp[−2πρ a], analytical in τ rather than u. It follows exactly that
ĝ=(π/120) τ⁻⁶ e^−1/τ ∫₀∞ e^−w/τ Φ(w,τ)dw,
Φ(w,τ)=∫₀^{min(1,w)} (w−q_h)^(5/2) A(q_h,w−q_h,τ)dq_h,
A(q_h,s,τ)=z′(1−z)² E[cos(2π(1−z)t)(2M+s)^(5/2)M^−6 e^(−2πρ a)].
All roots and powers in this formula are fixed by their positive real values and the local holomorphic extensions. For q_h,s≥0, the τ Taylor coefficients A_n have uniform bound C a₀^−n (1+s)^(5/2) for fixed a₀>0 by Cauchy; the bounded q_h range is crucial.

## Removing τ dependence from the Laplace density
Write Φ(w,τ)=Σ Φ_n(w)τ^n. Define I to be Volterra integration, (I f)(w)=∫₀^w f(s)ds; I⁰ is the identity. Then define exactly
mathcal F(w)=Σ_{n≥0} I^n Φ_n(w).
The estimate |Φ_n(w)|≤C a₀^−n(1+w)^(5/2) gives |I^n Φ_n(w)|≤C a₀^−n w^n(1+w)^(5/2)/n!, proving locally uniform convergence and positive-ray exponential growth. Ordinary convolution Fubini for small positive τ gives ∫ e^−w/τ I^n Φ_n=τ^n ∫ e^−w/τ Φ_n, and absolute summation follows from the same estimate. This establishes the exact representation in the displayed variable. The factor τ^(−9/2) is the natural Borel–Leroy normalization: w^(7/2+j) integrates to Γ(9/2+j)τ^(9/2+j). Near zero substitute q_h=w v: Φ(w,τ)=w^(7/2)∫₀¹(1−v)^(5/2) A(wv,w(1−v),τ)dv, jointly holomorphic after stripping the power. Volterra terms retain this holomorphic germ, with locally normal sum by the same Cauchy bounds. On either real interval separated by 1 the formula for Φ_n extends holomorphically to small complex neighborhoods (before 1 use q_h=wv, after 1 keep the real q_h endpoints); Volterra integration split at an earlier real point and normal bounds transfer that local analyticity to mathcal F. Nothing in this argument assumes the two branches at w=1 match, and no Borel summability of a full transseries is inferred.


## Exceptional square first-link flat density: w=1 is a physical branch switch, not a singularity of the initial germ

Use the exact first m=1 axial link density mathcal F(w) and τ=ρ/(2π) of the prior note. Its germ from 0<w<1 continues holomorphically through w=1 (after the harmless w^(7/2) branch at zero), in fact along every finite positive interval by extending the heavy-coordinate integral in the same formula. Let mathcal F_*(w) denote this analytic continuation locally across 1. Then the **actual positive-ray density** differs on w>1 near 1 by
mathcal F(w)−mathcal F_*(w)=−(512/18711)(w−1)^(11/2)+O((w−1)^(13/2)).
In particular the physically prescribed density has a genuine branch switch at 1 even though the initial analytic germ has no obstruction there. This is a precise phenomenon separating an exact physical Laplace density from continuation of its germ; no assertion about global growth of mathcal F_* or complete flat transseries summability.

Proof. For complex w near 1, extend the first-branch Taylor density before Volterra correction by
Φ_*(w,τ)=∫₀^w (w−q_h)^(5/2) A(q_h,w−q_h,τ)dq_h.
Use q_h=w z with z∈[0,1]; M at τ=0 is 1+q_h and 2M+w−q_h at τ=0 is 2+w+q_h, both away from zero uniformly near any fixed positive w interval. For each compact interval τ has a sufficiently small uniform complex disk for the analytic square root and exponent quotient, so Ψ_*=w^−(7/2)Φ_* is jointly holomorphic along continuation from zero. Taking τ Taylor coefficients, the same locally uniform Volterra construction mathcal F_* = Σ I^n Φ_{*,n} continues the exact germ; on any bounded w continuation domain, the finite path length and Cauchy bounds give the normal factorial majorant. This argument does not bound the τ disk uniformly when w→∞.

For w=1+ε real, the physical upper heavy coordinate is still 1, so Φ−Φ_* is minus the short integral q_h∈[1,w]. At q_h=1 the original z=1, z′=4/3. The factor (1−z)^2 gives a double zero, while the phase is 1, M=2 independently of τ (the variance factor is zero at z=1), and exp[−2πρ a]=1 there. Thus the quadratic leading coefficient of A at s=0 is exactly (4/3)^3·4^(5/2)/2^6=32/27, independent of τ. Integrating (q_h−1)^2(w−q_h)^(5/2) gives B(3,7/2)ε^(11/2)=(16/693)ε^(11/2), hence the displayed −512/18711. The remainder is uniform analytic in τ and O(ε^(13/2)). Since the leading coefficient is τ-independent, the n≥1 Volterra terms cannot change it: the difference densities vanish on [0,1], and each Volterra step above 1 raises the local threshold exponent by one. The same local Cauchy bounds make their remainder summable. This proves the exact branch-switch coefficient.

A local second exponential consequence (not the entire next Poisson sector): compare the physical first m1 axial link to the Laplace integral of its continued density truncated at any fixed 1+ε₀ close to 1. Their first discrepancy due to the w=1 switch is
−(π√π/27) τ^(1/2)e^(−2/τ)(1+O(τ))
in ĝ_{1,ρ}(e/ρ), before multiplying by reciprocal multiplicity and ρ² for D. Indeed combine the branch coefficient, Γ(13/2), and the exact prefactor (π/120)τ⁻⁶e^−1/τ; the discarded physical tail at 1+ε₀ is exponentially smaller by the earlier growth bound. This is a local within-link heavy-parameter action. Separate reciprocal modes such as the diagonal shell at length √2, and the m2 contribution at the first action, must not be silently identified with this threshold correction.
