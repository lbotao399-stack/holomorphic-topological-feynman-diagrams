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

The six-HPL presentation proves a slightly stronger arithmetic statement: at each odd prime p choose any single j_p with 1≤j_p<p. The resulting constructed motivic G(j_p/p) are algebraically independent. Indeed U=log((p−j_p)/j_p), V=log(p/j_p). At prime p their unit valuations are (0,1). Since j_p and p−j_p are coprime and at least one exceeds 1, choose a prime q dividing that one. Its U-coordinate u=v_q(p−j_p)−v_q(j_p) is nonzero. The Lie coefficient on unscaled C has three U and two V slots, with value 48 on (D_U,D_V); hence physical G has L(D_q,D_p) value −24u³, independent of the V-coordinate of D_q. For each smaller prime denominator p′ all positive integers occurring in the six-HPL symbol are ≤p′, so D_p kills every letter and the same chosen Lie derivation annihilates those marks. The triangular argument for algebraic independence is unchanged. This does not claim simultaneous independence of multiple numerators at the same prime (reflection already gives duplicates), or any independence of numerical periods.


The midpoint can also be adjoined as the first member of this motivic independent family. The exact table-free midpoint replays period_midpoint_fixed_hub_W5_direct_D1.py and period_midpoint_fixed_hub_W5_ramification.py respectively prove D_log2 G(1/2)=0 and D_log2² D_ζ3 G(1/2)=−56, with the weight-three Lie cut normalized by the primitive ζ(3) column in the quotient by products. Hence the genuine degree−5 derivation [D_log2,[D_log2,D_ζ3]] takes value −56 there: all other orders have an innermost D_log2 and vanish. The later odd-prime detectors vanish on the midpoint because its entire coaction is level two. This supplies exactly the first diagonal entry needed for the same triangular argument; its values on later members need not be computed. The claim concerns the specified motivic lifts only.


## Simultaneous different numerators: exact finite result

For fixed odd prime p, let u_j be the valuation vector of (p−j)/j on primes smaller than p, for 1≤j≤(p−1)/2 (discard the reflected duplicates). In the previous Lie detector replace D_q with an arbitrary rational linear combination A of unit derivations at primes below p. There are exactly two D_p slots and the D_p valuation of U is zero, so every surviving term has all three A slots on U and both D_p slots on V. Thus L(A,D_p)G(j/p)=−24⟨A,u_j⟩³. Coefficient extraction in the coordinates of A is rational polarization, and gives genuine homogeneous degree−5 derivations dual to every cubic monomial on u_j (scaling by its nonzero multinomial coefficient). If the row vectors u_j^{⊙3} are independent in symmetric-cube coordinates, linear combination yields an identity block on that p's marked motivic periods. All such derivations vanish on lesser prime denominator blocks; the midpoint first block is unchanged. The maximal-monomial argument gives algebraic independence of every resulting finite family.

The exact standalone period_rational_fixed_hub_prime_cube_rank.py independently constructs prime factorizations and the cubic matrix, then checks full row rank modulo the prime 65521 for all 302 odd primes p<2000, through the 999-by-sparse matrix for p=1999. This implies full rank over Q with no probabilistic assumption. Result: all the distinct reflected representatives from these prime denominators, together with the midpoint, are simultaneously algebraically independent as specified motivic lifts. The bounded census is not an all-prime rank theorem; the previous one-numerator-per-prime statement remains unrestricted.


## An infinite family with only dyadic geometric marks

Take one mark x=2^(−ℓ) for each prime exponent ℓ≥2. Choose any prime q dividing 2^ℓ−1. Its multiplicative order of 2 divides ℓ and cannot equal one (otherwise q divides 2−1), so it equals ℓ. Therefore q divides no earlier Mersenne integer 2^k−1 with 1≤k<ℓ. In the symbol at this mark U=log(2^ℓ−1), V=ℓ log 2. Thus D_q is pure U and D_2 pure V, and the same Lie detector L(D_q,D_2) takes value −24 v_q(2^ℓ−1)^3 ℓ² on G(2^(−ℓ)); on every earlier dyadic mark it vanishes. The midpoint can be adjoined first using its separate ordinary weight-three and unit bracket. This proves algebraic independence of all these constructed motivic periods despite the geometric marks having exclusively powers of two as their denominators. The actual alphabet ramifies also at primes of the difference from the other anchor; no numeric period-independence assertion follows. No Zsigmondy theorem is needed for the prime-exponent subfamily.

## Short verification from the fixed two-letter formula

The [six-HPL position-space derivation](period_rational_fixed_hub_six_HPL.md) defines the canonical motivic combination directly with letters 0 and 1 at the two rational endpoints. Internal logarithmic cuts inside these two letters have unit endpoint distance, so they vanish. In the complete weight-one symbol only successive outer letters survive. For the part at λ use 0 → −V and 1 → V−U; for the part at 1−λ use 0 → U−V and 1 → V. The terms with zeta constants cannot survive five weight-one cuts. [This rational replay](period_rational_fixed_hub_six_HPL_symbol.py) gives the same nine coefficients and Lie value independently of the moving-letter calculation, with no auxiliary W or D. The finite symmetric-cube census contains 138,374 reflected representatives including the midpoint.
