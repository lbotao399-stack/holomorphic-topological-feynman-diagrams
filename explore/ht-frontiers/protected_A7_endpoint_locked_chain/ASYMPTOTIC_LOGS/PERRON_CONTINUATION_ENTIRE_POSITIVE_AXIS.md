# All finite positive-real continuation of the protected logarithmic coefficient

This is a result about the fixed-source protected (6,7) logarithmic coefficient B(v), with v=1/raw held width. It does not give B's sign or zeros outside the prior finite sign interval and does not assert continuation of the full amplitude.

Let F be the fixed signed-grid Gram matrix in the original eight cycle coordinates with all four active raw widths set to −1, the held edge set to zero and the source edge omitted. Let X have the four active cycle columns followed by the source column, with column signs (+,−,+,−,+). Exact identities from the pinned signed-grid source give the held column as −X1 and
K=(XᵀF⁻¹X)^(-1), c0=det(F)/det(K)=4017022008>0.
Every entry of the symmetric K is strictly positive (positive definiteness of K is neither claimed nor needed). With θ the positive held width, block K+θ11ᵀ as (Dθ,kθ;kθᵀ,hθ). Before compactification the active change to F is X diag(1/y_0,...,1/y_3,0) Xᵀ with y_i=1/(1+x_i). Matrix determinant lemma yields compact a as c0 times det[[I+Y Dθ,Y kθ],[kθᵀ,hθ]], for Y=diag(y), after multiplying by ∏y_i. The compact d has formula c0 det(I+Y Dθ): introduce an independent (source-column)^2 coefficient and extract its affine coefficient in compact a. Both identities are polynomial in y, valid on zero-coordinate faces, and the checker independently matches the pinned affine a,d by all 32 Boolean raw evaluations. Their normalization for v is multiplication by v.

Write Dθ=D0+(1/v)11ᵀ, kθ=k0+(1/v)1. Set y=r s with s in the closed standard simplex, S=diag(s), and
P(v,s)=√S (vD0+11ᵀ) √S, g(v,s)=√S(v k0+1).
On the support of s, P is symmetric and strictly entrywise positive for every finite real v≥0. Its largest eigenvalue λ is positive and simple by Perron–Frobenius; all other eigenvalues on the support are strictly smaller. Off the support it has exact zero rows and columns, which cannot equal λ. Thus the full four-dimensional P has simple positive λ, even at every angular face. It varies continuously in v,s, as do its ordered real eigenvalues; on any compact real v interval times the closed simplex, λ and its gap from the other eigenvalues have uniformly positive minima.

For v>0, the normalized compact d is
v c0 det(I+(r/v)P);
its distinguished root is r_*=-v/λ, with radial derivative
c0 λ ∏_{j≠Perron}(1−λ_j/λ)>0.
At v=0, P=√s (√s)ᵀ and λ=1, so r_*→0 uniformly, and the derivative at the origin remains c0. The positive-gap branch is exactly the earlier near-origin branch. The determinant identities with √S follow by diagonal similarity in the interior and continuity on its faces.

At this root set Q=I−P/λ. Transform the upper-left block of compact a by the same similarity and its off-diagonal blocks accordingly. The term hθ det Q vanishes. With q=v/λ>0, the remaining term of normalized compact a is
v c0 q (√S kθ)ᵀ adj(Q)(√S kθ) = c0/λ · gᵀ adj(Q) g >0.
Indeed adj(Q) is the rank-one orthogonal projector to the Perron line times the strictly positive product of the other eigenvalues of Q. The Perron vector is strictly positive on the support, as is g there, so its inner product with g is strictly positive. The formula remains positive at v=0 by continuity (there g=√s, Q=I−√s(√s)ᵀ). This tracks the actual positive normalization, not merely nonvanishing.

The full local residue carrier is the signed radial differential −720·10^28 r^5 N(v,rs) a(v,rs)^(-3/2) d(v,rs)^(-7) dr, with angular factor ∏√s_j ds. At any finite positive real v, the compact support-uniform simple-root and positive-a margins give a common neighbourhood in the complex v variable locally and an angular-continuous radial contour isolating that d zero. Existence follows from the implicit-function theorem in v,r and uniform compactness over real s; holomorphic s is unnecessary. The signed numerator is polynomial. The local residues are holomorphic in v and uniformly bounded in s on smaller neighbourhoods, so the integrable angular average is holomorphic. Adjacent choices match by their real root and consistency of the positive a branch, and the first neighbourhood matches the established B germ. Therefore this branch of B has no singularity at any finite positive real v. No off-axis statement or behaviour at infinity is asserted.

## Reproduction

Run `python check-log-perron-entire-positive-axis.py signed_grid.cjs AFFINE` with the [immutable signed-grid source](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/0fa55bc802903cae4458b06036078d0ab9428611/explore/ht-frontiers/physical_even_path_obstructions/n10_complete_positive_widths/signed_grid.cjs) and the separately held canonical affine determinant. This checks the exact positive Gram reduction and all 32 normalized compact identities; the signed layers are not needed. Independent cold replay passed. The [reciprocal endpoint note](RECIPROCAL_ENDPOINT_REGULARITY.md) gives the separate large-v behavior.
