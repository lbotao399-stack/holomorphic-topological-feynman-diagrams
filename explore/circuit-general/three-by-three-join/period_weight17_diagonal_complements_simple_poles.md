# A diagonal universal fills the missing weight-17 primitive direction

The 28 fixed-letter ordinary simple-pole cells at weight 17 span exactly five nonsingle primitive directions by period_weight17_simple_pole_exact_obstruction.md. The diagonal universal \(B(4,X^8Y)\), in the same normalization as period_universal_branch_jump_ordinary_theorem.md, supplies the sixth. Its diagonal measure and even \(F\)-power are invariant under the six hub permutations, so the polynomial can equivalently be replaced by
\[
 \operatorname{Av}_{S_3}(X^8Y)=\frac{I_3^3-31 I_2^3 I_3}{162}.
\]
This equality of polynomial averages is independently expanded and checked in the replay. It is not an identification of that linear combination with either invariant separately.

Use the six nested scalar cuts in the earlier exact obstruction. On their unscaled primitive versions, a simultaneous modular annihilator of the simple-pole rank-five subspace is
\[
L=(911241582,\ 372814556,\ 345768336,\ 823236645,\ 1467746777,\ 580008029)
\pmod{2147483647}.
\]
The replay checks it kills all five independent previously computed simple-pole images. Their other exact columns lie in their span by the rational obstruction proof. The chosen linear combination is a derivation itself; in degree 17 it kills lower products and the single ζ(17) direction.

For the diagonal calculation take the common reflected square normalization. In the notation of period_weight18_B31_indecop.md let \(F_{\rm real}=K/2\), \(X=a-a'\), \(T=b+b'\), \(Y=(X-T)/2+\eta\), with \(\partial_\eta F=-(a+a')\). The primitive part uses only first \(\eta\), since higher odd powers give positive factors of ζ(2). Taking the first coefficient of \(\frac12 X^8 Y F^4\), dropping its exchange-antisymmetric \(X^9\) term and exchanging \(a'\) with \(a\), yields precisely
\[
\frac{X^8 K^4+8a\,T\,X^8 K^3}{2^5}.
\]
This is the polynomial actually computed. Expanding the four-term \(K\) gives 174 nonzero sectors. The one-sided reflected Mellin and ordinary HPL shuffle compute the weighted cut after complementing the outer binary letters with their reflection signs; cutoff/product justification is the same as the B31 theorem. The exact resulting residue on this diagonal master is \(1539745124\) modulo \(2147483647\), nonzero.

Therefore appending this diagonal master saturates the six-dimensional nonsingle primitive quotient at weight 17. Diagonal universals are not dispensable if the goal is to span that entire ordinary period quotient by the available master types. This is a universal scalar statement; the diagonal master has \(m+\deg P=13\), and the result above does not by itself realize it in a particular strict graph or assert full ordinary coordinates. Numerical quotient interpretation again uses the externally verified numerical Hoffman theorem.

Replay period_weight17_diagonal_complements_simple_poles.py with arguments '4 3 1'. It pins the complete residue, the lower functional checks, and the invariant polynomial average. It uses only the embedded weight-11 authenticated 6,883-byte asset (lower cuts at 3, 5, 7, 9 are exact finite algebraic checks).