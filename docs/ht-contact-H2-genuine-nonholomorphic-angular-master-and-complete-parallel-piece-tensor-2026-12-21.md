# A genuine nonholomorphic angular master: balanced matrix channel and exact full parallel-piece tensor

Fix H=2,T=1 and the ordered unweighted exterior primitives. A scalar two-terminal piece P has one short path on 0→x and two short paths on x→y (no direct edges), with edge order [a,x−a,b,y−x−b,c,y−x−c], internal blocks (x,a,b,c), and centered arm coordinates A=z_a−z_x/2, B=z_b−(z_y−z_x)/2, C=z_c−(z_y−z_x)/2. This is the independently normalized one-then-two piece from the higher-H short-path audit. Let ε₁₂=+1, m=3−i, κ₁=−1, κ₂=+1.

Take the balanced source `A_i B_l C_k z_(x,e)`. For y≠0 put R=|y|², t²=u_y²/R and use y's complex coordinates Z. The exact conditional transfer is

    −(32 π^11/15) κ_i ε_(lk) M_(m,e)(y),
    M_(m,e)=t² δ_(me)+2 bar Z_m Z_e/R.

This is a physical scalar transfer of homogeneous degree zero. Its trace is exactly 2, so its singlet channel is the constant I. But

    M=I+K,  K_(m,e)=[2 bar Z_m Z_e−|Z|²δ_(me)]/R

contains a nonzero traceless angular harmonic. The quadratic numerator of K is harmonic in all five real coordinates (same-color difference or mixed-color bilinear; no top dependence). Thus K restricted to S⁴ is pure degree-two spherical harmonic, not constant. A homogeneous degree-zero holomorphic polynomial would have to be constant, so this component cannot be represented by a holomorphic transfer. The two complex off-diagonal entries give a concrete test that their angular dependence changes an actual closed graph contact.

## Explicit obstruction to substituting the constant/holomorphic channel

Join n disjoint-interior copies of P between the same hubs and close by a direct edge 0→y, ordered first, with piece order as above. This is simple critical L=2n and E=1+6n, with 2+4n total vertices (N=1+4n relative to the distinguished origin). For n=2 it has degree sequence 2×6,3,3,3,5, different from the two earlier H2 non-theta graphs. The direct hub factor after the exact projective Dirichlet scale cancellation is −4π^(5/2) times normalized S⁴ angular measure, with no cutoff on unclosed positions implicit in that shorthand.

In the n=1 graph the off-diagonal balanced source i=e=1 and l=1,k=2 gives zero after closing, as does i=e=2 with l=1,k=2. Their transfers are respectively +(64π^11/15)bar Z₂Z₁/R and −(64π^11/15)bar Z₁Z₂/R. Therefore any constant surrogate reproducing the bare-edge closure of each source separately must assign zero to both. In the n=2 graph use these two sources on different pieces. Their normalized angular product is nonzero because E_(S⁴)[|Z₁|²|Z₂|²/R²]=4/35. The full ordered exterior contact is

    +65536 π^(49/2)/7875.

Substitution by the separately correct constant/holomorphic zero channels gives zero instead. This proves the nonholomorphic master matters at the **whole-graph** level, not only in a selected coordinate chart. Exact equivariant harmonic covariance is
`E[K_ij K_kl]=(16/35)(δ_il δ_jk−δ_ij δ_kl/2)`, confirming the distinct rank-one singlet and degree-two harmonic content without projecting away the latter.

## Complete balanced matrix moments at arbitrary n

For any indices on n balanced sources, strip their individual scalar prefactors and multiply by the direct hub factor just stated. The remaining exact value is

    E ∏_(r=1)^n M_(i_r,j_r)
      = [1/(5/2)_n] Σ_(S⊆{1,…,n}) 2^|S| (1/2)_(n−|S|)
           (∏_(r∉S) δ_(i_r,j_r))
           (Σ_(π∈Sym(S)) ∏_(r∈S) δ_(i_r,j_{π(r)})).

This follows from the standard real 5D Gaussian, with two complex coordinate pairs and one real top coordinate of variance 1/2, followed by the independent radial moment (5/2)_n. It is a complete normalized signed tensor on the balanced degree-four-per-piece sector, not just its trace.

## Full ordered tensor reduction beyond the balanced projection

The same graph family also has an exact **full unprojected** tensor rule, through the angular master rather than through constant gluing. Total source degree is 4n. Decompose arbitrary sources in the centered arm positions, midpoint x of each copy, and the common hub y. Matched short-arm widths enforce odd centered degrees. At any centered short vertex, an odd degree-m homogeneous arm polynomial P may be replaced by the sum of linear centered transfers with coefficient (∂_i P)(p_e)/(m·2^(m−1)) evaluated in its segment displacement p_e. This follows by conditioning its single internal Gaussian and integrating the centered mean (α−1/2)^(m−1) over the uniform reciprocal arm shape; hol-hol covariances vanish. Thus expand the resulting displacement polynomials in the two terminals of the segment. For each term all centers are now linear and the remaining test on a given midpoint is a homogeneous F(z_x,z_y) of x-degree j with polynomial hub coefficients. Hold its hub coefficients fixed when differentiating in x. Its normalized angular master at y is

    −8π^11 κ_i ε_(lk) /R ·
      [u_y² B(j+1,3/2) (∂_(x,m) F)(Z,Z)
          +(bar Z_m/2) B(j+2,1/2) F(Z,Z)].

The first term is absent at j=0; all beta integrals included are independently absolutely convergent. Multiply these exact scalar transfers and any remaining hub test, and take the unit S⁴ moment with the same −4π^(5/2) direct factor. Every term is a finite Gaussian sphere moment on the unit sphere, not a new multivariable rate integral. This determines the complete local tensor for all n in the specified order. Degree below four on a piece need not vanish: the minimal three-center source gives a bar-holomorphic vector of degree −1. Therefore it would be incorrect to remove unbalanced terms based on the constant serial-gadget degree rule.

For the collapse/limit comparison, conditional Gaussian shape bounds of a branch of internal degree k give C|y|^(k−4), uniformly in paired short heat cutoff ratios and after summing the fixed finite Wick channels. This follows after scaling terminal y to unit length: the short arm restricted shapes have bounded positive densities and the two surviving midpoint beta kernels are integrable at either endpoint. Product of all branch factors times the hub source is of total degree zero (Σ k+hub degree=4n), so no new origin singularity is introduced. Use the semidefinite Gaussian cutoff in the common hub coordinate only; the uniform graph-Laplacian massive projective Wick theorem identifies it with the canonical contact. The finite sums of independent post-Wick branch shape bounds allow the conditional factorizations and final sphere integration without a separate unregulated position-space interchange. The direct Gamma/volume factor is −4π^(5/2) as above.

The independent exact replay `ht-contact-H2-genuine-nonholomorphic-angular-master-and-complete-parallel-piece-tensor-replay-2026-12-21.py` checks both midpoint beta factors, the direct sign, 340 balanced matrix moments, the traceless covariance, graph critical counts, and the nonzero product of two zero-mean off-diagonals. This family lies in the same physical radial exterior-sum conventions, not arbitrary mark weights or a proposed modification of the regulator.