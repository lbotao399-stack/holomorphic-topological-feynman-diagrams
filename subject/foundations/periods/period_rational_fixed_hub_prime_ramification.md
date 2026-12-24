# Unbounded prime ramification and motivic algebraic independence in a strict marked graph family

Use the exact dimension-four marked graph of period_midpoint_fixed_hub_W5.md: two unit stars on fixed hubs \(0,1\) and one moving hub, with one further edge from the moving hub to an extra fixed point \(\lambda\in(0,1)\) on the axis. Its scalar is
\[
 G(\lambda)=-\frac12 \int_\mathbf C F(z)^2\frac{d^2z}{\pi|z-\lambda|^2},
 \qquad F=4iD_{\rm BW}(z).
\]
It is strict, positive, and fixed-external; the mark is not integrated. The theorem concerns the natural motivic lift produced by the fixed-letter hyperlogarithm expression. It does not assert numerical algebraic independence of the real values, nor does it apply to a no-external vacuum scalar.

## Universal word assembly for \(\lambda=1/(A+1), A>1\)

Put \(z=(1+w)/(A+1)\). The marked point moves to 0 and the main anchors are at \(-1,A\). Let the positive forms be \(dw/w,dw/(A-w),dw/(1+w)\), with corresponding letters \(0,+,-\), and use canonical fixed-alphabet single-valued hyperlogs. Then with \(r_0=\log\lambda=-\log(A+1)\), \(r_1=\log(1-\lambda)=\log A-\log(A+1)\),
\[
 F=-L_{+,-}+L_{-,+}-2r_0 L_+-2r_1 L_- .
\]
This follows by holomorphic differentiation and the zero regularized constant at \(w=0\): the difference is single-valued antiholomorphic, logarithmically bounded at punctures, and thus constant. Shuffle the square and prepend 0 to each functional word. Circle Stokes gives the value at infinity of this primitive for \(C=-2G\), with zero inner constant. Absolute convergence supplies genuine endpoint control as in the midpoint proof.

At infinity inversion swaps alphabets \(0,-1,A\) and \(0,-1,1/A\); its fixed-letter homomorphism in the sign-letter notation is \(\phi(e_0)=-e_0+e_+-e_-\), \(\phi(e_\pm)=e_\pm\). The single-valued constant ratio is therefore \(\phi(S_{-}^{(1/A)})^{-1}S_{-}^{(A)}\), evaluating at the common fixed point \(-1\). For each alphabet the simultaneous canonical associator fixed point is \(S_\sigma=Z_\sigma \operatorname{rev}(Z_\sigma)(Y)\) with \(Y_\sigma=S_\sigma^{-1}e_\sigma S_\sigma\), \(Y_0=e_0\), \(\sigma\in\{+,-\}\), by local monodromy cancellation. This is solved through homogeneous word weight five.

For the positive endpoint use \(w=At\) and account for the ordinary basepoint constant by the right factor \(\exp(e_0\log A)\). For the negative endpoint use \(w=-t\) and change signs of both nonzero forms. The positive endpoint tangent scaling, if changed, multiplies locally by a series in \(e_+\), so it does not affect \(Y_+\). Represent \(\log A=H_{-1/A}(1)-H_{-A}(1)\), \(\log(A+1)=H_{-1/A}(1)\). This produces a universal rational word expression in the **ordered** letters \(-A,-1,-1/A,0,1\), independent of any specialization \(A>1\) beyond the values of these symbols. In particular a generic representative such as \(A=4\) computes the universal coefficients, provided all three negative letters are kept as distinct formal letters; no rational special-value identities at that representative are used.

## Unit log cut table and exact Lie witness

Write \(U=\log A,\ V=\log(A+1),\ W=\log(A-1),\ D=\log2\). The ten endpoint differences among the ordered letters are:
\[
\begin{array}{c|cccc}
 & -1 & -1/A & 0 & 1\\\hline
 -A & W & W+V-U & U & V\\
 -1 & & W-U & 0 & D\\
 -1/A & & & -U & V-U\\
 0 & & & &0
\end{array}
\]
(entries denote logarithms of absolute distances). The normalized weight-one cut of a single letter is the difference of its two log distances to the path endpoints, with unit tangents at equal letters and the ordinary form sign included. In descending HPL encoding use path order right-to-left. Thus all five-cut coefficients are computed by a finite rational shuffle/endpoint calculation and this unit table, without evaluating any hyperlogarithm numerically.

For \(C\), among the ordered five-cut words ending in \(VV\) the only nonzero components are \(\mathrm{UUUVV}\mapsto-32\) and \(\mathrm{UUVVV}\mapsto64\). More strongly the degree-five Lie polynomial \(\mathfrak L=[U,[U,[[U,V],V]]]\), interpreted as the corresponding operator on cut sequences, evaluates to \(48\). In its exact cut evaluation, replacing one, two or all three \(U\) slots by \(D\) (summing over replacements at that degree) gives zero. The first result is replayed by `period_rational_fixed_hub_universal_prime_cut.py\); the Lie test and its substitution checks by `period_rational_fixed_hub_universal_prime_Lie.py\). Reversing all application words does not change this particular Lie polynomial because it has odd Lie length five.

## Arithmetic consequences for all odd primes

For any odd prime \(p\) take \(A=p-1\), and let \(q\) be any prime divisor of \(p-1\). The weight-one prime projection \(D_p\) is the rational valuation on units in the coaction, so \(D_p\) selects only \(V\) among the four unit labels. Similarly \(D_q\) selects \(v_q(p-1)U+v_q(2)D\); it kills \(V\) and \(W\) since the consecutive integers \(p-2,p-1,p\) are pairwise coprime where required. It follows that
\[
 (D_q,D_q,D_q,D_p,D_p)\,G(1/p)=16\,v_q(p-1)^3,
 \qquad
 \mathfrak L(D_q,D_p)\,G(1/p)=-24\,v_q(p-1)^3\ne0 .
\]
Sequences here are in application order, and the factors \(-1/2\) converting \(C\) to \(G\) are included. In particular the prime \(p\) cannot be omitted from the motivic unit alphabet.

For any smaller odd prime \(p'<p\), the letters of \(G(1/p')\) have all endpoint-distance prime factors dividing \(2p'(p'-1)(p'-2)\); no factor is \(p\). All residual words of iterated cuts retain those same letters, so \(\mathfrak L(D_q,D_p)\) kills \(G(1/p')\). For any finite list of distinct odd primes in increasing order, these weight-minus-five Lie derivations give an upper-triangular constant matrix on the corresponding homogeneous weight-five motivic periods, with the displayed nonzero diagonal. Each \(D_p\) is a derivation because it is the scalar projection of the infinitesimal weight-one coaction, and commutators of derivations are derivations. Invert the constant matrix to get derivations \(\partial_i\) acting by \(\partial_i G_j=\delta_{ij}\) on the finite set. If a nonzero rational polynomial relation held, select a nonzero monomial of highest total degree and apply the corresponding iterated coordinate derivatives: the result would be a nonzero rational constant, a contradiction. Thus the **constructed motivic graph periods at all odd prime reciprocal marks are algebraically independent over \(\mathbf Q\)**. This uses only the exact cut calculation and motivic derivation rule, not period-map injectivity or a conjectural cyclotomic basis.


## Independent pre-evaluated unit-symbol implementation

The separate `period_rational_fixed_hub_symbol_first_independent.py` never constructs the 422-word ordinary hyperlogarithm scalar vector. It evaluates each tangentially regularized ordinary endpoint word into its full weight-one tensor **before** constructing the noncommutative simultaneous two-endpoint associators. It reads every cut in path order, beginning at 0 and ending at 1, reversing the outer-letter HPL encoding on input; signs of the \(1\)-forms are included individually. It then multiplies endpoint coefficients in the unit-tensor shuffle algebra, solves the degree-by-degree fixed point, and performs inversion and the numerator contraction there. It reproduces the entire nine-word symbol:
\[
\begin{array}{c|rrrrrrrrr}
\text{chain}
&UUUVV&UUVUV&UUVVU&UUVVV&UVUUV&UVUVU&UVVUU&UVVUV&UVVVU\\ \hline
C&-32&-16&-16&64&16&16&32&-32&-32 .
\end{array}
\]
It independently confirms the Lie replacement polynomial \((48,0,0,0)\), from degree zero through degree three in the number of \(D=\log2\) replacements. In particular the overlap when the divisor is \(q=2\) cannot alter the result. The explicit independent \(\lambda=1/3\) endpoint normalization `period_third_point_fixed_hub_W5_Lie_control.py` uses \(\log 2\) directly (rather than as a difference of two rational letters) and yields the same residue \(48\) on \(C\), so it also checks the \(q=2,p=3\) specialization. Independent \(\lambda=1/5\) exact-word evaluation gives a rigorous interval containing the separate positive position check \(21.792599552959356\); see `period_fifth_point_fixed_hub_W5_Holder.py` and `period_fifth_point_fixed_hub_W5_position.py`.

The motivic choice is explicit: lift the normalized tangential endpoint words for rational punctures, define the two single-valued endpoint series by the displayed rational truncated monodromy equations, and take the normalized shuffle/primitive/inversion combination. All fixed comparisons use these lifts in the same rational iterated-integral algebra (or the common finite-prime union for any finite list), not lifts separately chosen from numerical identities. The degree-one coaction logarithm is in \(\mathbf Q^\times\otimes\mathbf Q\), with prime valuation linear functionals; signs of real endpoint differences and tangent reversals contribute only the torsion unit \(-1\), which is zero here. Composition across primes uses the coaction of the common rational alphabet category and the residue normalization fixed once above. The table's directed signs are read in application order. Under a convention writing left function-composition products, reversing each word leaves the chosen length-five Lie polynomial unchanged (the Hopf antipode on a primitive is negative identity and reversal contributes \((-1)^5\)), so the reported nonzero Lie sign is unchanged.


## Arbitrary numerator at each odd prime denominator

For each odd prime \(p\) choose any single \(j_p\) with \(1\le j_p<p\). The resulting constructed motivic \(G(j_p/p)\) are algebraically independent. For the proof, use \(U=\log((p-j_p)/j_p)\), \(V=\log(p/j_p)\) in the fixed two-letter symbol. The \(p\)-valuation is pure \(V\). Let \(A\) be a rational linear combination of unit derivations at primes below \(p\), and write \(u=A(U)\), \(v=A(V)\). The exact nine-word contraction gives
\[
\mathfrak L(A,D_p)C=48u^3-96u^2v,\qquad
\mathfrak L(A,D_p)G=-24u^2(u-2v).
\]
The mixed term is required because the symbol also contains words with three \(V\)'s. In the reciprocal case \(v=0\) for every lower prime divisor \(q\mid p-1\) used in the argument, so all reciprocal conclusions above are unchanged.

Let \(u_j\) and \(w_j\) be the lower-prime valuation vectors of \((p-j)/j\) and \((p-j)j\), respectively. Then \(u=\langle A,u_j\rangle\) and \(u-2v=\langle A,w_j\rangle\). Because \(j\) and \(p-j\) are coprime and at least one exceeds one, a prime \(q\) dividing one of these integers gives \(u^2>0\) and \(u-2v>0\) for \(A=D_q\). In particular the diagonal detector is nonzero. For each smaller prime denominator \(p'<p\), all the units in the two-letter symbol use only integers at most \(p'\); \(D_p\) annihilates all its letters, hence so does the Lie detector. The same triangular argument proves the assertion. This does not claim simultaneous independence of all numerators at one prime, nor any independence of numerical periods.


The midpoint can also be adjoined as the first member of this motivic independent family. The exact table-free midpoint replays period_midpoint_fixed_hub_W5_direct_D1.py and period_midpoint_fixed_hub_W5_ramification.py respectively prove D_log2 G(1/2)=0 and D_log2² D_ζ3 G(1/2)=−56, with the weight-three Lie cut normalized by the primitive ζ(3) column in the quotient by products. Hence the genuine degree−5 derivation [D_log2,[D_log2,D_ζ3]] takes value −56 there: all other orders have an innermost D_log2 and vanish. The later odd-prime detectors vanish on the midpoint because its entire coaction is level two. This supplies exactly the first diagonal entry needed for the same triangular argument; its values on later members need not be computed. The claim concerns the specified motivic lifts only.


## Simultaneous different numerators: exact finite result

For fixed odd prime \(p\) and reflected representatives \(1\le j\le(p-1)/2\), the correct polarized detector is the symmetric tensor \(u_j\odot u_j\odot w_j\), not \(u_j^{\odot3}\). Its cubic polynomial on rational test directions \(A\) is \(\langle A,u_j\rangle^2\langle A,w_j\rangle\). Taking polynomial coefficients in \(A\) gives genuine weight-minus-five derivations: each coefficient is a rational linear combination of Lie evaluations on finitely many rational choices of \(A\). This corrects the earlier omission of the \(V\) component of \(A\) in the arbitrary-numerator calculation.

For a sorted column \((a,b,c)\) of primes below \(p\), divide that polynomial coefficient by its multinomial scaling, and multiply by 3. This gives the integer entry
\[
u_j(a)u_j(b)w_j(c)+u_j(a)w_j(b)u_j(c)+w_j(a)u_j(b)u_j(c).
\]
The column factors used here are nonzero and do not affect rank. The [corrected exact replay](period_rational_fixed_hub_prime_polarized_rank.py) computes the mixed Lie coefficient from the nine-word symbol and independently checks the corrected matrix over the prime field of order 65521. It gives full row rank for all 302 odd primes below 2000, with rank 999 at \(p=1999\) and no exceptions. A full-rank integer minor modulo a prime is also full rank over \(\mathbf Q\). Thus the existing finite conclusion survives: all 138,374 reflected representatives including the separately certified midpoint are simultaneously algebraically independent as these motivic lifts. Reflection is consistent with the corrected polynomial because the valuation difference changes sign before squaring while the valuation of the product is unchanged. This is a bounded census, not an all-prime rank theorem; the one-numerator-per-prime result remains unrestricted.


## An infinite family with only dyadic geometric marks

Take one mark x=2^(−ℓ) for each prime exponent ℓ≥2. Choose any prime q dividing 2^ℓ−1. Its multiplicative order of 2 divides ℓ and cannot equal one (otherwise q divides 2−1), so it equals ℓ. Therefore q divides no earlier Mersenne integer 2^k−1 with 1≤k<ℓ. In the symbol at this mark U=log(2^ℓ−1), V=ℓ log 2. Thus D_q is pure U and D_2 pure V, and the same Lie detector L(D_q,D_2) takes value −24 v_q(2^ℓ−1)^3 ℓ² on G(2^(−ℓ)); on every earlier dyadic mark it vanishes. The midpoint can be adjoined first using its separate ordinary weight-three and unit bracket. This proves algebraic independence of all these constructed motivic periods despite the geometric marks having exclusively powers of two as their denominators. The actual alphabet ramifies also at primes of the difference from the other anchor; no numeric period-independence assertion follows. No Zsigmondy theorem is needed for the prime-exponent subfamily.

## Short verification from the fixed two-letter formula

The [six-HPL position-space derivation](period_rational_fixed_hub_six_HPL.md) defines the canonical motivic combination directly with letters 0 and 1 at the two rational endpoints. Internal logarithmic cuts inside these two letters have unit endpoint distance, so they vanish. In the complete weight-one symbol only successive outer letters survive. For the part at λ use 0 → −V and 1 → V−U; for the part at 1−λ use 0 → U−V and 1 → V. The terms with zeta constants cannot survive five weight-one cuts. [This rational replay](period_rational_fixed_hub_six_HPL_symbol.py) gives the same nine coefficients and Lie value independently of the moving-letter calculation, with no auxiliary W or D. The corrected finite polarized-cubic census contains 138,374 reflected representatives including the midpoint.
