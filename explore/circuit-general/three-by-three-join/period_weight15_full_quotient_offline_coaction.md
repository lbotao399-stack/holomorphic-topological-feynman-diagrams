# Fully offline coaction audit of all three non-single weight-15 directions

For the ordinary masters \(M_7[1]\), \(A_6[I_2]\), and \(B(6,I_3)\), independently of the weight-15 BBV tables, take the three degree-minus-15 derivations
\[
[D_3,[D_3,D_9]],\quad [D_3,[D_5,D_7]],\quad [D_5,[D_3,D_7]].
\]
The infinitesimal Brown cuts and tangential shuffle regularization are those in period_q6_ten_star_weight21_primitive.md. The lower coordinates are built offline: the pure \(\zeta(w)\) coefficient for \(w=5,7,9\) is obtained by exact duality, convergent double shuffle, and one-leading-one extended double shuffle, in the indicated single-plus-products spanning sets. The algorithm checks the full ranks 2,3,5 and the projected functional kills all lower positive products; \(\ell_3\) gives 1 on \(\zeta(3)\). Thus each nested commutator is a well-defined functional on the weight-15 motivic indecomposable quotient and annihilates the single ζ(15) direction (explicitly checked).

The two ordinary Fourier vectors regenerate 872 and 766 convergent descending words. For the diagonal \(B(6,I_3)\), use the same real reflected Mellin representation as the full ordinary evaluation. In its primitive image only the first odd jump parameter \(\eta\) survives: higher odd powers give explicit factors of ζ(2) or higher products. Write \(a=\log t,\ b=\log t-2\log(1-t)\) and use primes for \(u\), with \(X=a-a'\), \(T=b+b'\), \(U=2(I_{10}-I_{01})\) and \(K=U+U'+ab'+ba'\). Here \(I_{10}-I_{01}\) is the difference of the positive-form two-letter words in the reflected variable. The real dilogarithm block is \(K/2\), its jump derivative is \(-(a+a')\), and \(I_3=T(9X^2-T^2)/4\) at zero jump with \(\partial_\eta I_3=(3T^2-9X^2)/2\). The normalized primitive integrand polynomial is therefore
\[
\frac{(3T^2-9X^2)K^6
 -12\,a\,T(9X^2-T^2)K^5}{2^8},
\]
where symmetry exchanged \(a'\) and \(a\) in the second term. It comes directly from the product rule and the factor \(1/2\) of the prescribed jump formula; it is not a numerical projection.

Take the primitive reflected Mellin transform on each separated real monomial, discarding explicit positive-weight constants from the leading-zero endpoint. Multiply its two strict harmonic tails by stuffle under the common cutoff. This yields 9,744 single cutoff word coefficients, SHA-256 b25c7f8af28d99bf139d94aa4431236c78f4e8836aa4a919807dc742dd9e7b28. Some words may start with index one; the exact coaction applies the shuffle regularization. In the common cutoff the polynomial constant uses stuffle regularization, but its difference from shuffle is a sum of products by the usual regularization comparison: the change acts only on the powers of the leading-one parameter via the positive-weight Gamma factors. An isolated pure-ones discrepancy is also a multiple of the single ζ(15) direction or a product, and both are killed by the three commutators. Thus this is the same primitive class as the absolute period. No finite-cutoff divergence is interpreted as a period by itself.

Modulo \(p=2147483647\), the three columns of evaluations in the stated order are
\[
 \begin{pmatrix}
1048320 & 84241920 & 518336513\\
2101397887 & 2118073087 & 765596414\\
2124259327 & 2054586367 & 910852094
\end{pmatrix},\qquad \det=622948684\pmod p.
\]
All denominators are checked invertible. This fully offline witness independently confirms the three nonsingle primitive directions. Together with the one single-zeta direction it saturates the exact weight-15 primitive rank 4 previously verified in ordinary BBV coordinates. For a numerical claim about the homogeneous quotient use the external numerical Hoffman theorem, not the modular residue alone. The result does not claim algebraic or ungraded numerical independence of complete graph scalars.

Replay: period_weight15_full_quotient_offline_coaction.py. It requires standard Python plus SymPy for exact small lower-weight linear solves and reads no outside data.