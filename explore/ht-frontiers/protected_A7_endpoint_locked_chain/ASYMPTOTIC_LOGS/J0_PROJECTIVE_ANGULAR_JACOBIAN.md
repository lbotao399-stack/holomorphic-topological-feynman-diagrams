# Exact projective Jacobian and cancellation in the reciprocal J(0) angular measure

Let D,k be the top block and coupling of the exact signed five-coordinate Gram reduction at raw w=0. On the interior simplex use u>0, Σu_i=1. Put t=D u, p_i=u_i/t_i, q=Σp_i, s=p/q. Let Q0=I−diag(p)D. Its right and left null vectors are u and t, respectively. It is similar to I−sqrt(diag(p))D sqrt(diag(p)), whose zero eigenvalue is simple and whose other three eigenvalues are positive; write τ>0 for their product. Thus adj(Q0)=τ u tᵀ/(u·t).

Differentiating p gives DP=diag(t)^(-1) Q0 and DP u=0. Let L be the matrix with columns e_i−e_4 for i=1,2,3. The oriented three-coordinate simplex Jacobian for s is det([Ds L,s]); this equals the determinant in the first three coordinates because the first three columns have zero sum and s has sum one. Since Ds=(I−s 1ᵀ)DP/q and s=p/q, column operations give det([Ds L,s])=q^(-4)det([DP L,p]). The matrix [L,u] has determinant one, and DP+p1ᵀ sends its columns to [DP L,p]. The rank-one determinant lemma without invertibility therefore gives
det(D_s simplex)=q^(-4) 1ᵀ adj(DP) p.
By adj(DP)=adj(Q0) diag(t)/∏ t_i, and Σ p_i t_i²=u·t, this simplifies exactly to τ/(q⁴∏ t_i)>0.

The radial determinant identities at r=−q are d′=c0 τ/q and
a*=c0 τ(k·u)²/(u·t).
For a*, either use the Schur-block adjugate expression and normalized Perron vector (u_i/√s_i) divided by √(q u·t), or direct similarity to Q0. The d′ expression is the derivative of the simple radial factor. Combining the angular square-root weight, the positive simplex Jacobian, and the extraction of a*^(-3/2) from the radial residue gives
sqrt(∏u_i) (u·t)^(3/2) / [c0^(3/2) q⁶ (∏t_i)^(3/2) sqrt(τ) (k·u)³].
One full τ power has canceled algebraically from this part of the density. In the full residue the factor d′^(-7) and the rational degree-six Taylor factor remain. In particular the remaining pointwise sign is entirely the sign of that Taylor factor times the fixed negative physical normalization. This does not determine the angular integral J(0).

Independent exact rational identity probes at four interior u vectors are in `check-J0-projective-jacobian.py`, arguments pinned signed_grid.cjs and canonical affine JSON. The analytic derivation proves the identities for all interior u, not only the four probes. No signed layer or numerical quadrature is needed for the determinant/Jacobian part.

Use the [pinned signed grid](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/0fa55bc802903cae4458b06036078d0ab9428611/explore/ht-frontiers/physical_even_path_obstructions/n10_complete_positive_widths/signed_grid.cjs). Both analytic identities and their associated exact checkers were independently audited. No protected affine data or signed layers are distributed.
