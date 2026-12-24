# Single shortest pair never suppresses the leading Borel radius (fixed sources)

For every SPD Gram Q whose shortest reciprocal shell consists of a single pair, the sharp ordinary Borel radius is R=πλ/√max(q(a),q(b)), including **all** real-phase cases and the equal-modulus pole locus. The noncancellation is an exact consequence of the fixed source vectors; no genericity assumption about effective pole phases remains in the single-shell theorem. A real-phase branch has two actual normalized radial singularities at its candidate roots (real or purely imaginary); distinct nonreal poles have the previous four, unless additional dominant conjugate branches overlap, in which case the combined numerator below remains nonzero.

Let α,β,γ and η be the complex orthonormal variables and shortest-shell phase in the generic note. The two partial-fraction amplitudes at u=0 obey the exact simplification
A_a/p_a=−U, A_b/p_b=+U,   U=γ/[8(α−β)], p_a=4α², p_b=4β².
Indeed K(0,0)=−γ(α+β)/2 and p_a−p_b=4(α−β)(α+β). Crucially
Re U = [d·(a−b)]/[8 q(a−b)]=1/(8Q₁₁)>0.
This identity is invariant under the orthonormal choice.

If one effective phase ηp_i is real, Re(η A_i)=±(ηp_i)Re U≠0. At real phase p_eff>0 the even/odd normalized parity functions are real hyperbolic, and for p_eff<0 real trigonometric. At the two candidate roots their joint numerator is the nonzero real amplitude times e^∓z₀, with z₀ real or purely imaginary. Therefore the conjugate collision cannot cancel. For a concrete off-diagonal real-phase case take Q=[[4,−1],[−1,1]]. The inverse numerator is (u+v)²+3v², so the unique shortest pair is ±(1,0) and λ=1/√3. Dominant a has q(a)=3>q(b)=1 and Q a=(3,0), so it is parallel to the reciprocal shortest vector in orthonormal space, giving negative real effective pole and two radial singularities at normalized z=±i. Its exact sharp radius is π/3.

It remains to check equal modulus q(a)=q(b), which means Q₁₂=−Q₁₁/2. Because the literal poles p_a,p_b are distinct, the only possible overlaps within the single shell are a real self-overlap, handled above, or ηp_a=overline(ηp_b). At the latter shared denominator the two leading amplitudes add, up to their common positive normalization, to
ηA_a+overline(ηA_b)=(ηp_a)(−U+overline U).
The hyperbolic/parity numerator is also common because both pole modulus and source norm are equal. Now Im U≠0 on this whole equal-modulus locus: otherwise L^−T d would be parallel to L(a−b), or d=(1,−1) parallel to Q(1,0)=(Q₁₁,−Q₁₁/2), impossible. Thus even the distinct-branch conjugate collision survives. If no overlap occurs, the generic argument applies branchwise. In every case the dominated coefficient proof and Abel limit furnish a nonzero leading singularity and sharp R.

Scope: a multi-shortest shell can still admit extra real cancellations not considered here; the common-phase finite model from the generic note remains available. This proof does not establish continuation/summability.
