# Independent raw six-site prism numerator and exact SO(3) projection

Use selected marked edge 34 in canonical order 01,02,03,12,14,25,34,35,45, x₅=0. Write c=x₃−x₄,s=x₄, and use real sphere S¹⁴ in (x₀,x₁,x₂,c,s), with unit-Jacobian real transformation and unchanged holomorphic volume factor. The rigor of the absolute radial replacement follows from the q cluster proof in the interlayer note. No trivalent Coulomb reduction is needed for this alternative formula.

Write rᵢⱼ=xᵢ−xⱼ, U=x₀−x₁, V=x₃. In the fixed heat mark sector, the bottom two bare propagators supply only the s anti directions after the mark fills the c anti directions. Their determinant is
  −2(u_c bar(z_s)−bar(z_c)u_s) / (|c+s|³ |s|³).
The remaining six anti directions come from the six top/rung propagators. There are exactly two nonzero determinant assignments: each rung fills one direction at its top site, and the top triangle fills one at each top site in a cyclic assignment. The two ordered lists of rows (zero-based positions in 01,02,03,12,14,25, grouped top then rung at each top vertex) are [0,2,3,4,1,5] and [1,2,0,4,3,5]. Each row permutation is odd; the endpoint signs give first positive, second negative.

Define the two quadruples of real cross-product vectors
  A=(r₀₁×r₀₃, r₁₂×r₁₄, r₀₂×r₂₅, x₃×x₄),
  B=(r₀₂×r₀₃, r₀₁×r₁₄, r₁₂×r₂₅, x₃×x₄).
Let D=|c|³∏_{edges other than 34}|rᵢⱼ|³. The exact formula in terms of the symmetric trace-free projection STF is
  q = [1/(576π⁵)] ∫_{S¹⁴} (STF(U,U,V,V)·[STF(A)−STF(B)])/D dσ.
Before averaging the integrand numerator in the same original convention is 16(e·U)²(e·V)²[∏(bar(e)·Aᵢ)−∏(bar(e)·Bᵢ)] with prefactor 1/(16384π⁵). Indeed each edge-pair contraction gives −2i bar(e)·(r×s), and its quadruple product gives 16. The simultaneous SO(3) average acts on the irreducible rank-four STF space, of dimension nine. Projection on helicity e^⊗⁴ has conjugate norm (e·bar(e))⁴=16; Haar averaging its rank-one operator thus gives 16/9 times the identity on the STF subspace. This yields 16·16/9 divided by 16384π⁵, i.e. 1/(576π⁵). This averaging commutes with the integral by the absolute bound and an SO(3)-invariant sphere. It is an exact alternative representation, not a value.


## Replay

The [standalone checker](verify_prism_direct_stf_q.py) compares the direct determinant and two-term helicity numerator on 150 shapes, then the STF projection and Haar cubature on 30. No integral estimate is inferred.
