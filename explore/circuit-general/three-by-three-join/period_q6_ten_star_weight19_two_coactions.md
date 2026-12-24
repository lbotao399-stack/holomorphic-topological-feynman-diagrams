# Independent small-asset weight-19 quotient test

Use the complete graph components, universal kernels and ordinary Fourier vectors of the [nine-star](period_q6_nine_star_top_three_weights.md) and [ten-star](period_q6_ten_star_top_four.md) evaluations. This replay regenerates both 12,430- and 10,568-word vectors but does not use any weight-19 reduction table. In the column order \(M_9[1],A_8[I_2]\), take the two scalar derivations
\[
[D_3,[D_3,D_{13}]],\qquad [D_5,[D_5,D_9]].
\]
Each \(D_w\) is the usual weight-w infinitesimal Brown cut followed by a rational de Rham indecomposable functional. The cut orientation, word reversal and endpoint regularization are explicit in the accompanying replay. The weight-3 functional is normalized on \(\zeta^{\mathfrak l}(3)\). The weight-13 functional is the BBV coordinate of the single ζ(13), verified to vanish exactly on all lower positive Hoffman-product inputs before modular reduction. Weight 5 and weight 9 require no external tables: a finite resolution by ordinary duality, convergent double shuffle and one-leading-1 extended double shuffle expresses each admissible index in a spanning set formed by ζ(w) plus lower products. The algorithm independently checks depth spaces by exact dimensions 2 and 5, respectively, and solves the complete rational change of basis, then uses the ζ(w) coordinate. For numerical relations to transfer to these rational motivic coordinates we use the external numerical Hoffman theorem; this is the same external input as the W19 full BBV rank test.

Both degree−19 commutator derivations annihilate all positive-weight products and the weight-19 single-zeta direction. The calculation checks the latter and a product control explicitly. The exact rational evaluations modulo the prime \(2147483647\) are
\[
\begin{pmatrix}
1229386559&1873980343\\
717258703&807337901
\end{pmatrix},\qquad \det\equiv888487663\pmod{2147483647}.
\]
This certifies two independent indecomposable directions modulo the single ζ(19). The actual q6 ten-star weight-19 component has a nonzero \(A_8[I_2]\) coefficient, so it adds the second direction to the nine-star graph's weight-19 sector. This modular proof is independent of the weight-19 rational-table rank calculations; it does not evaluate the full ordinary coordinates and does not assert that these components have been extracted from ungraded complete graph values.

Replay [The replay](period_q6_ten_star_weight19_two_coactions.py) takes only the 54,172-byte compressed weight-13 asset https://www.nikhef.nl/~form/datamine/mzv/complete/mzv13.prc.bz2 (SHA-256 2e5ed925b29cb9c5dadf87a7055e57ad8875d49d48c4c491e5374b20f6ad304c). A local copy may be supplied as argv[1].