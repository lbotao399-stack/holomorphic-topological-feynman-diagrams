# Independent review of the reconstructed arbitrary-flavour comparison

9 December 2026. Reviewed against the original operators, the actual primary
theorems, and newly recomputed exact coefficients. Missing historical commits
and historical score receipts are not premises of this review.

## Mathematical comparison

The reviewed proof is
[`recovered_comparison.md`](../../explore/twisted-holography-N4/finiteN_k2/determinant-sector/general-flavour-endpoint/recovered_comparison.md).

1. **Original relative complex.** The dual joint kernel is the positive
   adjoint of the original odd-relation quotient, with every even character
   equation retained. The original endpoint Laplacian is
   \(\kappa(\lambda)+\kappa(\mu)+2N|\lambda|\), where
   \(\kappa(\lambda)=\sum_i\lambda_i(\lambda_i+1-2i)\).
   Its zero eigenspace is the actual relative endpoint cohomology by the
   positive factorial pairing.
2. **Actual induced terms.** I checked [Cheng–Kwon–Lam, arXiv:0801.0914v2](https://arxiv.org/pdf/0801.0914),
   equations (4.1)–(4.3), Proposition 4.1, Corollary 4.1 and the proof of
   Theorem 5.1. The full relative multiplicity is Hom from their literal
   induced Koszul term. Their proof splits the Casimir block of that same
   term. The reconstruction does not apply a non-exact Hom functor to an
   arbitrary replacement resolution. Nonnegative omitted odd weights
   justify truncation to the actual finite term.
3. **Arrow correction.** The review requested and the proof now states
   both arrows: the induced differential is \(Y_r\to Y_{r-1}\), whereas
   precomposition on Hom increases \(r\) and is the dual endpoint
   differential. Under the positive pairing it is \(\Delta_1^\dagger\);
   its original transpose is \(\Delta_1\). The corrected orientation is
   consistent with removal versus multiplication of an empty variable.
4. **All endpoint multiplicities and the actual width map.** I checked
   both shifted multisets and their unique shuffles. They give empty degree
   \(N(k-s)\) in the full complex and one-sided cochain degree
   \(L-Ns\). Corollary 5.1 applies directly only to the one-sided
   rectangular covariant module. The full comparison additionally uses
   the actual Hom calculation, the injective restriction at \(c=0\),
   and equality of the resulting complete multiplicities. The original
   inclusion is its positive adjoint. The width refinement of the
   original polynomial homotopy follows from
   \(k-c(\square)\ge1\) on every active branching constituent.
5. **Actual linear and nonlinear maps.** I independently checked
   [Akin–Weyman, Journal of Algebra 197 (1997), 559–583](https://www.academia.edu/76954083/Minimal_Free_Resolutions_of_Determinantal_Ideals_and_Irreducible_Representations_of_the_Lie_Superalgebra_gl_m_n_),
   equation (4'), Theorem 4.4, equations (47)–(48), Corollary 4.2 and
   equation (50), and [Raicu–Weyman, arXiv:1411.0151v2](https://arxiv.org/pdf/1411.0151),
   Section 2.3, the minor specialization of Theorem 3.1, and Lemma 3.3.
   The explicit odd operators give an actual supermodule before its
   character is compared. The physical plus-sign contraction is the
   adjoint of multiplication by the original odd bilinear. It is not the
   minus-sign symmetry contraction. The polynomial comparison degrees
   \(N(s-t)\) and \(1+N(s-t)\), the scalar endomorphism lemma, and the
   minimum-rectangle cone argument force invertible diagonal blocks.
   Their finite triangular inverse establishes the comparison with all
   retained strands, including nonlinear connecting maps.
6. **Zero rank and stabilization.** At \(N=0\), the original odd
   bilinear products and their positive Gram scalars give the stated
   exterior/Koszul subcomplex; higher corrections cannot return to empty
   degree zero. The boundary formula and stabilization have explicit
   zero-rank arguments. At positive rank, the original stabilization is
   multiplication by the new diagonal empty meson to power \(N\) in the
   equivalent even-and-odd coinvariant presentation. Its vacuum scalar is
   \(N!k!/(N+k)!\). The same triangular argument proves nonvanishing
   on retained endpoint summands.

No unresolved gap was found in these reconstructed arguments after the
arrow and zero-rank scope corrections. The resulting onset is
\(L=(k+1)(N+k+1)\), ghost degree \(1-(k+1)^2\), with the stated
rectangular external pair. The claim concerns auxiliary cohomology;
survival under a nonzero physical differential at or beyond onset is not
inferred.

## Independent exact receipts

Both default verification commands were run separately after generation
and exited successfully without rewriting their certificates:

```sh
python explore/twisted-holography-N4/finiteN_k2/determinant-sector/general-flavour-endpoint/verify.py
python explore/twisted-holography-N4/finiteN_k2/near-rank-comparison/verify.py
```

The endpoint receipt contains 909 original differential columns, 5,535
original odd-relation columns, 4,612 original even-action columns, 6,815
signed superalgebra anticommutators, and 18,778 raw monomials in nineteen
complete finite complexes. The recovered Laplacian identity is checked on
every relative highest basis vector in all fourteen endpoint complexes,
including scalars \(0,2,4,6\).

The separate nonlinear calculation reconstructs both harmonic joint
kernels, every cofactor translate, a 22,320-term source, a 22,392-term
first image, a 3,600-term primitive, and an 858-term target. Its complete
25,920-term preimage obeys the exact **adjoint** chain identity with
coefficient \(-36\). All 88,348 archived term records replay exactly.
The compressed archive is 499,895 bytes, SHA256
`2292c7e8d72e0b23ba3d6ea222be935378e58b6d4e45e26aded222484de16474`.

The coefficient \(-36\) is stated only in that adjoint normalization.
The physical forward differential descends to the odd quotient and does
not generally preserve the chosen dual-kernel polynomials. No unsupported
forward polynomial identity has been inferred.

## Remaining computational scope

At physical rank two and three auxiliary flavours, the theorem gives
\(18<24\) for the level-36 charge sector, establishing existence of a
lift. The complete expanded three-flavour representative and its full
sequence of physical descent columns remain uncomputed. The existing
stable `descent.py` requires at least as many auxiliary flavours as
slots and cannot simply be run with three flavours. A distinct effective
finite-flavour contraction is needed for that expansion.

## Independent root replay before publication

The integration session separately read the complete reconstructed proof and the cited primary theorem passages, then ran both default verification commands without rewriting any certificate. Both commands exited with status zero; the nonlinear replay reproduced every byte of the complete compressed archive. The source hashes, output logs, archive hash and exact score arithmetic are in [the root receipt](2026-12-09-general-flavour-root-replay.json). This review restores the earlier unavailable checkpoint only; it awards no second credit for the same theorem.
