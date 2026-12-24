# Beyond the tuned DN cusp: a signed quadratic master and no logarithmic classes

This extends MIXED_EAR_DN_CUSP_ACTIVE_EAR_SOURCE_REVERSAL.md for the **same two actual competing equal-chord DN labels**, same two odd marks, same exterior and no conductance gate. Use the compensated ordinary hol ear source γ, with |γ|≤1, and a finite smooth tanh marker (the linear comparison also satisfies the following formal expansion). On compact positive x bands, the old oriented folded density has
  x F_DN,γ(w;x) = C_γ,h(x) w + D_γ,h(x) w² + O(w³),       w=|x1/x0|↓0.
Here the constant pin is exactly zero. Below is an exact finite-part master for D. Its sign and nonzero status at the tuned γ are **not asserted**. More generally the density has an all-finite-order asymptotic series in integer powers of w, with even analytic-type coefficients and odd weak-boundary coefficients. There is no logarithmic term or noninteger power of w. At the source tuner only C is canceled; the next allowed term is quadratic, and if its signed master also vanishes the remainder is O(w³). No convergence of the full series is assumed.

## Exact native time variable exposing the weak measure

Use the canonical equal mixed P chart with real-reflected 01 and ordinary source terminals 0,2, and fix native reflected conductance (a_mathrm{ref}=1). Write native edge weights (02,03,12,13,23)=(b,c,d,e,f) and parameterize the three edges incident to vertex2 as
  (b,d,f)=m (u_1,u_2,u_3),   u_i>0,  Σu_i=1.
Let L=c+e, D0=L+ce, and
  τ_o=m D(m),  D(m)=D0 + m A1 + m² A2,
  A1=u1u2 L+u1u3(1+e)+u2u3(1+c),   A2=u1u2u3.
This is the ordinary tree polynomial grounded at native2 (or the direct expansion of its minor). Also put
  P=m(P1+m P2), P1=u2 L+e u3, P2=u2u3,
  K=D0+m K1+m² P2, K1=u2 L+(1+e)u3.
The signed real precision cofactor at reflected native0 equals τ_o: deleting vertex0 removes the only signed off-diagonal. The cofactor at native2 is τ_o+4ce: its ordinary and signed minors differ only by the product around the 013 triangle, whose two determinant terms change by 4ce. Hence the variance ratio defining the mixed excess precision obeys the **exact** identity
  a_dim−1=(Var native2−Var native0)/Var native0=4ce/τ_o.
Set z=τ_o/(4ce)>0, so a_dim−1=1/z. This is a native time variable, not a physical width or a conductance cut.

The exact bare native log measure μ and pin factor of the previous cusp proof combine to
  μ /√(Var X · G_phys)
   = (√8/(2π)) [P K^(3/2) (bcdef)^(3/2)/τ_o^5] dlog b dlog c dlog d dlog e dlog f.
Indeed Var X=τ_o/(8τ_del), G_phys=τ_o/K, and the deleted tree factor cancels. With χ=(c,e,u1,u2), base measure (dchi=dlog c,dlog e,du_1du_2), integrate in z with weight (W_chi(z)) given exactly by
  Wχ(z)= z^(−1/2) (√8/π)(ce)^2 (u1u2u3)^(1/2)
             · (P1+m P2) K(m)^(3/2) /[D(m)^(9/2)(D(m)+mD′(m))].
This follows from (dlog b,dlog d,dlog f=dm,du_1du_2/[m u_1u_2u_3]) and (m^{-1/2}dm = z^{-1/2}·2√(ce D)/(D+mD′) dz). Its exact pinned-edge leading density is (z^{-1/2} W_{0,chi}), where
  W0χ=(√8/π)(ce)^2 (u1u2u3)^(1/2) P1 / D0^4,
  ∫W0χ dχ=√8/315.
The last integral is the same Dirichlet and reciprocal strong-variable integral as in the exact leading cusp master.

### Uniform shape analyticity near z=0

Put (n=mD0/(4ce)). Then (z=n(1+a n+b n²)) with nonnegative coefficients a,b bounded by absolute constants, independently of all strong conductances and simplex fractions. This follows from (ce/D0≤1), (ce/D0²≤1/4), (A1≤2L+2). Likewise (mP2/P1≤z) (using P1≥u2 L), (m K1/D0≤9z), and (m² P2/D0≤4z²) on real z≥0; the corresponding normalized polynomial coefficients in n obey the same bounds. The inverse n(z) therefore exists on one common small complex disk and is uniformly analytic there: for example the perturbation of n on a sufficiently small fixed disk is strictly less than half its radius and its derivative is uniformly close to one. Choose the positive analytic branch of the half powers near their unit arguments. It follows that (Wχ(z)=z^{-1/2}W0χ,Psi_chi(z)) with Ψ uniformly analytic, Ψχ(0)=1. In particular uniformly (|Wχ(z)-z^{-1/2}W0χ|≤C W0χ z^{1/2}) for small positive z.

The normalized mixed covariance (c_chi(z)=mathrm{Cov}(X,Y)/mathrm{Var}(X)), with X the reflected active vertex and Y the other active vertex, is also uniformly analytic there. Its exact cofactor expression is
  cχ(z)=[bK−P+c(f(1+d+e)+de)] / τ_o.
The numerator divided by m has constant (u_1 D0+u_2(ce−L)+u_3(c+ce−e)) of magnitude ≤D0, and higher normalized coefficients bounded by the same inequalities as D and K. On positive z, |cχ|≤1 by the known native covariance triangles. Thus all shape-dependent regular coefficients below have uniform local z Taylor bounds.

Globally the pin weight has (int Wχ(z) dz dχ<∞) by the original mixed cap. Define the finite part
  J_FP = ∫ dχ ∫₀∞ [Wχ(z)−z^(−1/2)W0χ] dz/z .
It is **absolutely** convergent as written: near zero use the uniform O(z) relative error and ∫W0χ<∞; at infinity use finite total actual pin weight and ∫₁∞z^(-3/2)dz. No sign is assigned to J_FP.

## Explicit quadratic master

For x>0 use r=ear conductance ratio, v=dimensionless radial scale, θ=ear split, and (F_gamma=1+gamma(	heta-1/2)). Take (Y) with normalized density exp(−Y²)/√π, (m_0=x(1-	heta)), (b=xsqrt{	heta(1-	heta)/(vr)}). Overlines below mean expectation at (m_0+bY) and derivatives are with respect to the real argument of h or H=h′.

For the P mixed chart put (kappa=1+r), (D_gamma=2gammakappa vF_gamma³/x), and define
  Q0=Fγ⁴ ̄H + Dγ ̄h,
  Q1=θx[Fγ⁴ ̄H′ + Dγ ̄H]−Dγ ̄h,
  Q2=(θx)²/2 [Fγ⁴ ̄H″ + Dγ ̄H′]−Dγ θx ̄H.
The four folded pure rays (independent old1 sign η and ear/product sign τ) have reduced exponent (v[kappa(1+w²)-2w(cχ η+rτ)]), mean (m_0+	au 	heta x w), and primitive multiplier (Dγ(1-	au w)). The excess precision/Wick multiplier common to them is Φ(w²v/z) with Φ(a)=(1−2a)e^(−a). Thus their regular sum S has pin (S0=4e^{-kappa v} Q0), independent of old shape, and exact w² coefficient
  S2=4e^(−κv)[Q2+2vr Q1+(2v²(cχ²+r²)−κv)Q0].
This is direct summation of the even Gaussian expansion, not a mixed-shape estimate.

Let (deta=r^{-1/2}(1+r)^{-5}v^{-1/2}dr,dv,d	heta), and (C_m=sqrt2/(4π^{3/2})). These are the verified common mixed prefactors in the exact cusp master. In the orientation where P reinforces E when added, the dimensionless coefficient of (w²) in xP is exactly
  P2 = C_m ∫ Wχ(z) S2 dχ dz dβ  − 3 C_m J_FP ∫ v S0 dβ .
For E use (q=a_mathrm{ref}/C_mathrm{deleted}), (kappa=1+q+r), covariance coefficient (c_E=1-q), the same Q formula with this κ, and likewise S2^E. The exact active quadratic is
  E2 = [1/(3π^{3/2})] ∫ √q r^(-1/2) (1+q+r)^(-5) v^(-1/2) S2^E dq dr dv dθ .
The full positive active deleted law has mass one and cancels out of this expression. Consequently (D_{gamma,h}(x)=E2−2P2). Every integral here is absolutely convergent with the specified finite-part difference; this formula does not infer its sign at the tuned source. For a physically integrated old0 band, multiply this dimensionless D by the existing old0/outer weighting with the corresponding (x^{-3}) (since (w²/x=|x1|²/x³)).

For the linear-marker comparison only, the active coefficient reduces to the exact check
  E2=(8/2079)[−1−(5/2)γ−(13/4)γ²−(5/8)γ³−(3/20)γ⁴].
Indeed after v moments the q,r law is Dirichlet with shapes (3/2,1/2,7/2) for (q,r,1)/(1+q+r). It gives E[r/κ]=1/11 and E[((1−q)²+r²)/κ²]=3/11. The remaining split integral is (8/2079) ∫[−Fγ⁴+γFγ³(3−11θ)]dθ, yielding the polynomial. This check does not sign the mixed finite part or the actual finite-marker tuned result.

## Why no w² log, and why no other algebraic classes occur

For the pin S0 contribution let b=w² v and g(a)=1−Φ(a). Subtract (W0χ z^{-1/2}) from Wχ and use (g(a)=3a+O(min(a²,a))). In the leading subtracted piece, the exact entire-line integral is (∫₀∞ z^{-1/2} g(b/z)dz=4√π √b). In the remainder the linear integral is (3b J_FP); the error is O(b^(3/2)) after splitting z<b, b<z<1 and z≥1 and using the proven relative O(z) boundary error. The estimate also holds for b≥1 by the finite absolute z^{-1} integral. The difference of Φ from one when multiplying w² S2 costs O(w³), using (∫ Wχ |1−Φ(b/z)|≤C√b) after shape integration. The regular folded remainder is even and O(w⁴) with uniform Gaussian bounds. All needed radial moments of v are finite. This proves the precise quadratic expansion and excludes w² log.

At any higher finite order, first expand the even regular ray factor in w, with coefficients polynomial in cχ(z) and Gaussian-moment domination; bounded smooth tanh derivatives (or the conditional linear marker) justify the finite remainders. Near z=0 multiply this by the uniform analytic Ψχ and expand in z. A monomial z^(n−1/2) integrated against Φ(b/z) up to fixed z0 gives exactly
  b^(n+1/2)[ Γ(−n−1/2,b/z0) − 2 Γ(1/2−n,b/z0) ] .
The incomplete-Gamma small-argument series has denominators (k−n−1/2) or (k+1/2−n), never zero for integer k, so it contains integer powers of b and just the half-integer boundary power b^(n+1/2), with coefficient ( (2n+2)Γ(−n−1/2)). No resonance can produce a logarithm. The post-Taylor shape remainder z^(N+1/2) permits integer b expansion through N+1; splitting z≤b from z>b bounds its remaining contribution by O(b^(N+3/2)). At z≥z0 the finite shape mass and bounded negative powers of z give ordinary moments. The large-v set b≳1 has exponentially small Gaussian weight. These estimates justify the finite expansions after all integration. Integer b powers yield even powers of w; half-integer b powers yield odd powers of the nonnegative ratio w. This is a full finite-order asymptotic classification, not a convergence theorem or a guarantee that a particular next coefficient is nonzero.
