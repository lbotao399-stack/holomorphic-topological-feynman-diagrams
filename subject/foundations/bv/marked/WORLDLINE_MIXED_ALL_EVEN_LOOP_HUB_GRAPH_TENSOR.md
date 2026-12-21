# Complete even-loop H=T=1 contacts for K_{2,L} plus the hub edge

Let L≥2 be even. Take distinct hubs joined by a direct edge, and L internally disjoint two-edge arms. This is the simple graph K_{2,L} plus its hub edge, with V=L+2, E=2L+1, relative block count N=L+1, cycle rank L, and critical H=T=1 relation E+1=2N. Orient all arms from the origin hub to the hub separation y; let a₁,...,a_L be the other internal positions. Order relative blocks (y,a₁,...,a_L), each with real orientation (Re z,Im z,u), and order edges
     
    (y, a₁,y−a₁, a₂,y−a₂, ..., a_L,y−a_L).
     
Prepend holomorphic tops in this order. The result concerns the oriented exterior derivative of the ordered primitive product only, not arbitrary graph factors or a weighted sum of individual marks.

The complete contact in this orientation is
     
    [2 i (−1)^(L/2) π^(2L+3/2)/(L+1)]
      ∂_(z_(a₁)) ... ∂_(z_(a_L)) δ₀ .
     
Odd L gives zero, as required by the general odd-loop exterior theorem.

## Complete tensor by finite symmetry

The general Ward theorem gives cutoff-independent point support and pure holomorphic order L. Choose matched widths and compact bump invariant under the commuting L swaps a_j↔y−a_j. Each swap permutes two degree-one primitives, giving −, and changes the sign of the ordered holomorphic tops (determinant of the relative scalar coordinate transformation −1). Their product is invariant but the oriented real integration reverses sign, so the functional is odd under each swap. A holomorphic monomial omitting any z_(a_j) is unchanged by its swap and is killed. Degree L then forces exactly the monomial F=Π_j z_(a_j), with no hub factor. Therefore its value determines the full distribution, including its derivative sign (−1)^L=+1.

## Exact common normalization at all even L

Use a compact radial hub bump and L compact internal cuts taken to infinity first. The proof of removing internal cuts is uniform at any finite L: if a derivative hits an internal cut of radius R, its single short-arm wide shell without the complete internal projection is O(1), since the maximal raw coefficient costs ρ^−2, the other edge's raw coefficient integrates O(ρ), and its linear insertion supplies O(ρ). The derivative costs O(R^−1). All other arms fully fill their internal anti/top block, using their determinant to replace the maximal vector by v(y), so their shell estimate is O(|y|/ρ), summable down to ρ≥|y|/2 with total O(1). Multiply the direct-edge coefficient O(|y|^−2), integrable on the compact hub support in d=3. Thus every internally differentiated term vanishes uniformly in edge widths and the hub-derivative term can be evaluated masslessly by dominated convergence. The general exterior theorem equates this iterated evaluation with joint compact exhaustion in any fixed bump shape.

For each short arm the massless conditional residual is −(4π/r)v_top, r=|y| and v_top=u_y/2. The minus is the actual internal wedge sign: at formal vectors e₁,e₂, i_(e₁)ω_a∧i_(e₂)ω_(y−a) has internal anti/top coefficient −1 after projecting away the y differential. The scalar 4π/r is twice the real perpendicular second moment of |a|^−3|y−a|^−3. In Schwinger variables, conditional complex covariance is s₁s₂/(s₁+s₂), and the exact scalar is π^(3/2)Γ(1/2)/[Γ(3/2)²r]=4π/r. The mean terms are parallel and their determinant vanishes. The direct arm leaves i_vω_y.

Because L is even, the L short signs multiply to plus. The anti/top radial wedge d'χ∧i_vω_y=d'χ(v)ω_y has plus sign, with d'χ(v)=rχ'(r)/2. The exterior Ward prefactor before moving Ω first is (−1)^(deg Ω+1)=+1, since deg Ω=L+1 is odd. Moving d'χ past Ω gives −; the E=2L+1 negative primitive signs give a second −. These cancel. The complex-to-real paired block conversion contributes (−2i)^(L+1), with no interblock sign because each anti/top block has degree two. Radial integration ∫χ' dr=−1 then yields the phase i(−1)^(L/2). The top direction cosine moment on the hub sphere is
     
    ∫_(S²) (u/r)^L dσ = 4π/(L+1)
     
for even L. Thus the magnitude is exactly
     
    2^(L+1) Γ(3/2)^(2L+1) (4π)^L [1/(2^L·2)] [4π/(L+1)]
       = [2/(L+1)] π^(2L+3/2).
     
The independent integer exterior/rational check even_loop_hub_graph_exterior_check.js explicitly tests L=2,4,6; L=6 gives −2iπ^(27/2)/7. L=4 agrees with the previous direct-first five-arm calculation.

## Diamond orientation comparison and another four-loop zero

At L=2 the direct-first result is −2iπ^(11/2)/3. The original oriented diamond in the contact packets used block order (x,y,w) and edge order (x,y,y−x,w,y−w); identify a₁=x and a₂=w. Rewriting from that orientation to the current one swaps the first two edges (degree-one primitive permutation sign −), the first two holomorphic block tops (−), and the first two real oriented blocks (−). The latter two signs cancel each other, leaving net − from the edge order. Hence the earlier +2iπ^(11/2)/3 and this direct-first −2iπ^(11/2)/3 agree exactly.

For a separate simple four-loop zero without K3,3 symmetry, take a K4 and a triangle sharing exactly one vertex. It has V=6,E=9,L=4, but the proper K4 interior subgraph has v_c=4,e_c=6,L_c=3 and margin (v_c−1)−H L_c=0. Its six anti/top primitive one-forms saturate the six internal slots and are all annihilated by the same nonzero anti/top Euler vector. Their wedge is identically zero, so the whole product and contact are zero before any cutoff limit. This is a local exterior tangential obstruction rather than a vertex-permutation obstruction. No claim is made for arbitrary weighted marks, operator reductions, or entry 10.