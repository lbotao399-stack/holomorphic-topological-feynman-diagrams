# Exact joint angle-and-ear reduction for the reciprocal-only cancellation density

This is an exact reduction of the actual original opposite NN cancellation label, not a sign theorem in the unresolved displaced interval. It applies when s=|u|/A≥1 (indeed s≥1/2 suffices for reciprocal support; below use s≥1 for uniform bounds). Integrate **both** the reciprocal angle and the compensated-ear length jointly, retaining the signed Wick subtraction and calibrated coarea cancellation. Every such fiber is an elementary weighted quadratic triangle with explicit edge formulas. What remains is a signed outer native-shape/Beta comparison. Unlike bounding the bare and Wick terms on independent angle slabs, this representation keeps their same quadratic and support throughout.

## Original signed density as exact signed triangle integrals

Write v=1/w and V=1/(2s). The normalized physical density is
   4Aρ(u)=∫₀^V v² p_tent(sv) [−E*(v)+2K*(v)] dv,
where K* and E* are the calibrated reciprocal density quotients (density in v divided by v). Use the audited swapped native mixed chart, c=b/α (signed or its absolute value when summing σ), β=P/α≥1, G=β−c²>0. Put CΓ=F₁(1)·8/11=1024/3465 and let U have the exact Beta(5,3/2) law. Then
   K*(v)= CΓ ∫ K_native(z,y) (√G/π)
       · Σ_{σ=±1} ∫₋₁¹ E_U[Q^−3/2−3(β−1)U v² Q^−5/2] dr dzdy ,
   Q=(1−U)(1+vr)²+U(1+βv²−2σcv).
Indeed, differentiate the positive NN ear difference from scalings 1−v to 1+v, write the length as 1+vr, and divide the positive length measure by v. The 1/a in the Gaussian ray cancels the a in the ear derivative. Under the Γ(1) radial law the differentiation weights U in Beta(4,3/2) and gives Beta(5,3/2). Under the Wick Γ(2) law, F₂′(a)=−aF₁″(a); the resulting common normalization gives the factor (3/2)uU with u=8lR v²/α=2(β−1)v². This verifies the signed coefficient and that the exact same Q, not two independent precision upper/lower bounds, appears. The active formula is the same with β=1, c=q, no Wick, and native factor (5/48)(1+q²)√(1−q²)/π dq in place of K_native√G/π.

Change variable x=vr and combine v and r before the signed outer mixing. The triangle is Δ_V={(x,v):0≤v≤V, −v≤x≤v}. The exact mixed fiber is
   T_σ(U,c,β,s) = ∫_{Δ_V} v p_tent(sv) [Q(x,v)^−3/2 −3(β−1)U v² Q(x,v)^−5/2] dx dv,
   Q(x,v)=(1−U)(1+x)²+U(1+βv²−2σcv).
The full density integrates T_σ over U∼Beta(5,3/2) and native z,y, with the explicit positive prefactors above, then combines the physical coefficients −E+2K. For the active fiber simply delete its Wick term. Consequently the 2D integration of two correlated coordinates is fully eliminated by the formulas below, leaving mixed outer coordinates (z,y,U) and active (q,U). No angular mesh, extrapolation in v, or marginal sign comparison is needed for this exact reduction.

There is also **exact subtraction before the outer mixture**. For this named branch E*(0)=2K*(0). On both active and mixed fibers replace Q^−3/2 by Q^−3/2−1; the common discarded fiber is
   ∫_{Δ_V} v p_tent(sv) dx dv = 2 ∫₀^V v²p_tent(sv)dv = 7/(480 s³).
The weighted outer sum of these discarded terms vanishes by the exact coarea identity, since the bare Q value at v=0 is one for both σ and all U. This produces a genuinely coarea-cancelled complete signed triangle observable, useful for interval work at reciprocal-only offsets: the leading cubic cancellation is not a numerical cancellation of two independently large bare approximations. For s≥1, Q≥1/4 because |x|≤v≤1/2 and 1+βv²−2σcv≥(1−v)². Also U βv²≤Q (since 1−2σcv≥0), so the signed Wick-to-bare factor is bounded by three. These simple bounds and finite ∫K_native√G justify absolute Fubini before splitting off the pin term. All transforms are in the original tent normalization.

## Exact elementary polynomial triangle evaluator

For 0<U<1 and the open native shapes set
   X=√(1−U)(x+1),  Y=√(βU)(v−σ c/β),  q₀=U(1−c²/β)>0 .
Then Q=q₀+X²+Y², the transformed domain is an explicitly affine triangle and the Jacobian is constant [(1−U)βU]^−1/2. The first integrand has polynomial degree ≤3 in (X,Y) multiplying Q^−3/2; the Wick one degree ≤5 multiplying Q^−5/2. Endpoints U=0,1 have measure zero in the outer law. The following exact recurrences close all required polynomial moments with straight edges and one elementary triangle master.

Write r=(X,Y), and I_p(P)=∫_Δ P Q^−p for the transformed triangle. Split any polynomial into homogeneous P_d. For p=5/2 the divergence identity is
   I_(5/2)(P_d)=[∮ (r·n)P_d Q^−3/2 dl −(d−1) I_(3/2)(P_d)]/(3q₀).
Indeed ∇·(r P_d Q^−3/2)=(d−1)P_d Q^−3/2+3q₀ P_d Q^−5/2. Only the p=3/2 polynomial moments remain.

For those, decompose P_d=H_d+|r|² R_(d−2), H_d harmonic, using R=0 when d=1. A completely rational construction is to evaluate P_d(1,i)=α+iβ (not the native β) and take H_d=[α Re(X+iY)^d+β Im(X+iY)^d]/2^(d−1). Then P_d−H_d vanishes on both complex lines Y=±iX, hence is divisible by |r|². For d≥2 set
   F=−∇H_d/d + r R_(d−2)/(d−1).
For d=1 set F=−∇P₁. Direct differentiation gives
   I_(3/2)(P_d)=∮ (F·n) Q^−1/2 dl − q₀·[d/(d−1)] I_(3/2)(R_(d−2))   (d≥2),
and only the edge term for d=1. The identity follows because the numerator of ∇·(F Q^−1/2) is Q div F−r·F, whose top degree is P_d and whose lower part is q₀ d/(d−1) R_(d−2). This is a degree-two reducing recurrence, valid also at degree 3; it avoids the spurious degree-3 resonance in trying to reduce the Q^−5/2 moments directly.

For the remaining I_(3/2)(1), use the removable origin vector field
   V(r)= (r/|r|²)[q₀^−1/2−(q₀+|r|²)^−1/2],  div V=Q^−3/2.
On an edge write r=h n+τ t with signed distance h and unit tangent t. If h=0 its flux is zero. Otherwise its flux primitive in τ is
   sgn(h)/√q₀ [ arctan(τ/|h|)
       −arctan( √q₀ τ / (|h|√(q₀+h²+τ²)) ) ].
This follows by the substitution z=τ/√(q₀+h²+τ²) in the second term of the flux. Sum primitive differences on each edge, choosing increasing τ along the edge interval; n is outward. The field is continuous at r=0, so no winding or interior pole caveat is needed.

All other edge integrals use a positive a₀=q₀+h² and J_(n,p)=∫τ^n(a₀+τ²)^−p dτ. Reduce n by J_(n,p)=J_(n−2,p−1)−a₀J_(n−2,p) for n≥2. The odd base is J_(1,p)=(a₀+τ²)^(1−p)/(2(1−p)); the even base J_(0,1/2)=arsinh(τ/√a₀), with neighboring half-powers from
   τ(a₀+τ²)^(1−p)=(3−2p)J_(0,p−1)+2(p−1)a₀J_(0,p).
At p=3/2 the first coefficient vanishes and directly gives the standard rational-square-root primitive; at p≤1/2 it can be solved downward. Thus all needed entries are elementary functions evaluated at the straight triangle edge endpoints. Polynomial moments from the independently subtracted pin are immediate.

This provides an exact joint signed reduction and a way to construct correlated enclosures over the outer shape/Beta coordinates without any unchecked physical sign. In particular it does not use positivity of a marginal to infer the sign of the remaining mixture. Mathematically the only unverified operation now needed for a global sign in the reciprocal-only part is a rigorous outer signed comparison; the fiber formulas themselves are exact. No GitHub writes were made.
Audit/use: the companion exact integer replay verifies the homogeneous polynomial identities for all 20 monomials of degrees one through five. Because edge formulas contain q₀⁻¹ factors while the **combined** original fiber is uniformly integrable, the edge pieces must first be recombined at each outer coordinate; no separate outer Fubini for those possibly singular edge terms is asserted. A practical rigorous outer enclosure should use the original Q≥1/4 correlated bracket bound on excluded outer endpoint strips and the elementary combined fiber on compact outer boxes. Near q₀=0 it is also appropriate to keep the original triangle form or use an analytic cancellation expansion rather than directly interval-evaluating individually large edge terms.

## Uniform alternative correlated series in the reciprocal-only region

At fixed original ear coordinate r, Beta U and shape, put M=(1−U)r²+βU, L=2[(1−U)r−σ cU], A₀=1+Mv², and θ=vL/A₀. The full integral is invariant under (r,σ)↦(−r,−σ), so replace the ray pair by its even sum before mixing. Since |L|≤2 and L²≤4M by the weighted square inequality, |θ|≤2m/(1+m²)≤4/5 for m=v|L|/2≤1/2. This bound is uniform for s≥1, even at arbitrarily large native β. The exact correlated ray bracket, after evenization, becomes
   A₀^−3/2 Σ_(n≥0) [(3/2)_(2n)/(2n)!] θ^(2n)
      · [1−(3+4n)(β−1)U v²/A₀].
The identity follows from the two binomial series and (5/2)_(2n)/(3/2)_(2n)=(3+4n)/3; it preserves the Wick subtraction coefficient at each order, not just after summing two independently bounded positive expansions. In particular if (β−1)U v²/A₀≥1/3 then every coefficient is nonpositive, giving an exact negative (unless zero) fiber sector before the outer mixing. Otherwise there is still at most a single coefficient-sign transition as n increases.

The absolute remainder from n≥N is bounded uniformly by Σ_(n≥N)(2n+1)(4n+4)(16/25)^n, since (3/2)_(2n)/(2n)!≤2n+1 and (β−1)Uv²/A₀≤1. This is a closed elementary geometric-polynomial tail, or the signed tail can be dropped in an upper once all its coefficients are nonpositive. For each fixed r,U,n, the remaining positive or signed v term times the exact tent polynomial is a finite combination of ∫v^k(1+Mv²)^−p dv, with half-integral p, evaluated by the same elementary J recurrence without an angle mesh. This is an alternative analytic route that may be numerically more stable near coarea corners than subtracting separately singular affine-triangle edge pieces. The sector sign and remainder are proved; no sign is inferred for the full exterior mixture.
