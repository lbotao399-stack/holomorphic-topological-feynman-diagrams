# Exact cyclic determinant and finite apparent set for the rational rank-eight angular operator

Consider exactly the unnormalized odd-subtracted angular fiber F of K5_MIXED_CYCLE_POSITIVE_FIBER_RATIONAL_T_ORDER.md, with output divided by π solely as a constant normalization. Use the indicated rational eight-dimensional basis \((U_{a,0},U_{a,1},U_{b,0},U_{b,1},X_a,X_b,1,\Delta)\), and let M be its first-order matrix. Write \(A=t^2+2t+5\), \(B=t^2-2t+5\), \(H=t(t^2+4)AB\). For the output row \(r_0\) and its cyclic successors \(r_{j+1}=r_j'+r_j M\), an exact rational factorization is
\[
 \det(r_0,\ldots,r_7)=
 \frac{1215\,2^{18}\,P(t^2)}
      {t^9(t^2+4)^{10}A^{16}B^{16}}.
\]
The primitive polynomial P has degree 25. Here are its coefficients in ascending degree:
["-1359411621093750000","7225396923828125000","5217763603759765625","-12749357677958984375","-24994895748827734375","-18869308144080790625","-6230779124563050625","487585366719981375","1266844108934223575","491264974464083585","68350250779142410","-14489783038475798","-9817361576844374","-2712709368350650","-539431380198418","-95448577537426","-15693833675442","-2084472932550","-179469931347","-5428333059","689987501","100124907","5992035","160035","1755","45"]

## Portable exact certificate

Use k5_mixed_cycle_rank8_cyclic_det_factor.cjs. It works with BigInt polynomial arithmetic. Since \(8HM\) is integral polynomial and \(16r_0\) is integral polynomial, set \(\widetilde r_j=16\,8^j H^j r_j\). The exact finite recurrence is
\[
 \widetilde r_{j+1}=8H\widetilde r_j'-8jH'\widetilde r_j+\widetilde r_j(8HM).
\]
Then compute the integer-polynomial determinant by fraction-free Bareiss. It has degree 153; the factors extracted first are \(t^{19}(t^2+4)^{18}A^{12}B^{12}\); the residual content is \(1215\,2^{134}\) and its primitive residual is \(P(t^2)\). Dividing the row-clearing factors \(16^8 8^{28} H^{28}\) gives the displayed formula. Evaluation at t=1 reproduces the prior independent Taylor-jet determinant \(-45861188536096677/34359738368000000000\).

The script independently certifies irreducibility of P over Q by the finite-field Rabin check mod 53: degree is preserved, \(X^{53^{25}}\equiv X\pmod P\) and \(\gcd(P,X^{53^5}-X)=1\). If d is a root, its norm from \(\mathbb Q(d)\) equals \(-P(0)/45\), whose 3-adic valuation is −1. Thus d is not a square there, and adjoining \(t=\sqrt d\) doubles the degree. It follows that \(P(t^2)\) is irreducible over Q of degree 50, in particular squarefree and coprime to every displayed denominator. This is factorization over Q, not a count based on approximate root recognition.

## Singularities of the cyclic scalar equation

At a zero of \(P(t^2)\) the rational first-order system is ordinary. Its analytic solution matrix has nonzero analytic determinant; the scalar solution Wronskian differs from the displayed cyclic determinant only by that analytic nonzero factor. An adapted analytic scalar basis has strictly increasing vanishing orders whose sum exceeds \(0+\cdots+7\) by exactly one (a simple Wronskian zero). The only possibility is \(0,1,2,3,4,5,6,8\). Thus there are exactly fifty finite apparent singularities, all simple in this Wronskian sense, with these exponents and no logarithmic monodromy.

The remaining finite singular points come from H. At \(t=0,\pm2i\), the elliptic block degenerates at \(d=0,-4\); its nontrivial nodal unipotents survive the t pullback and occur in the full cyclic module. At the four zeros of \(A B\), d is ordinary for the elliptic block but the independent a or b twist has nontrivial sign monodromy, so these are genuine as well. Infinity is genuine: in the elliptic block the Legendre parameter \(d/(d+4)\) tends to one as \(t\to\infty\), giving a nontrivial power of the nodal transvection. The determinant in the specified t-coordinate behaves as a nonzero constant times \(t^{-43}\); this is not asserted to give the full local exponent table at the genuine poles. There are no other possible finite poles of the monic cyclic scalar equation, since its coefficients are obtained by inverting the cyclic matrix over the ordinary domain of M.

This exact determinant applies to the rank-eight original angular observable in the named rational basis convention; it does not assert the same determinant or singularity census for the rank-seven algebraically normalized observable, an integrated shape tube, or the full multivariate period.
