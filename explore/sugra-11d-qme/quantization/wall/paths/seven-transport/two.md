# Seven vectors at fifth weight five

The [seven-vector point theorem](README.md) holds for the full range
$$
                       5\le\lambda_5\le\lambda_1\le12.
$$
Only the triple restriction $H$ at $\lambda_5=5$ needs a further argument. We use the same [four-field relations](triples.py) on two moving rows at once. The auxiliary vectors now have arbitrary Young symmetry $\lambda-(5^5)$.

## The four-momentum frame

Keep the four ordinary arguments ordered until the final projection. Take their independent momenta as rows of a frame completed by any last row. Number the directions $1,2,3,4,5$ in the following formulas and $0,1,2,3,4$ in the [calculation](two.cpp). The first four directions are horizontal. The last is vertical. A polarization at row $r$ may have any label other than $r$. Count vertical covectors positively and vertical vectors negatively.

For a quadratic field the maximum count is two, attained on $Y_i=(z^5)^2e_i$ for horizontal $i$. Count one occurs on the sixteen divergence-free fields
$$
                 2z^jz^5e_i-\delta^j{}_i(z^5)^2e_5,
                     \qquad 1\le i,j\le4 .
$$
The triple has to give five more vertical covectors than the number of vertical polarization and auxiliary labels, since the determinant exponent is five. Thus the possibilities are three squares with one vertical label, or two squares and one count-one field with no vertical labels. In the four-field equations every quadruple used has at least two squares. Their shared covector gives one strip besides the other three free momenta and leaves at most four extra lower labels. Thus the fourfold restriction vanishes identically as in the [original test](README.md#three-insertions-at-four-momenta).

Before imposing any equations, we can remove a set of entries by explicit boundaries. Use a primitive on one cubic, one quadratic and four high slots. At the frame retain the coefficient on
$$
                    (z^5)^3 e_u,\qquad (z^5)^2e_b
$$
for arbitrary horizontal outputs $u,b$ and otherwise horizontal polarization and auxiliary labels. Any array of such values gives a polynomial. Each of the five lower indices uses the last column of the inverse frame, canceled by one copy of the determinant. The resulting five cofactor columns depend only on the first four rows, each with order five. Only the first four rows are used to transform the upper labels. Hence the result is independent of completion and every high slot has order at least five. Its triple boundary, up to the alternating sign, evaluates the chosen entry on
$$
                       Y_a,\quad Y_b,\quad z^a z^5 e_u ,
                       \qquad a\ne b,u .                           \tag{1}
$$
Indeed only the first and third fields have nonzero bracket and give the prescribed cubic. In particular the entries in (1), choosing a single $a$ for each $u,b$, can all be made zero independently. These ordered subtractions preserve the four-field relations since the triple boundary factors through the bracket and the tested relations kill the alternating bracket sum. They preserve the frame identities by polynomiality. One can work initially on the auxiliary tensor space with the required Young projection and project the primitive again at the end.

## Two moving rows

Take the first two rows as active. Let $m$ be the sum of their two momentum degrees. Process $m$ from low to high. In the [frame differentiation formula](README.md#ordered-five-momentum-calculation), action on an active row lowers this sum by one. In the equation at order $m-1$ only the active rows need to be considered once lower orders are zero. In particular retain the Hessian term only if the output label is active, and the polarization correction only on an active row. The four-field relations are homogeneous for this grading, as also checked on input.

Call the other two polarizations and all auxiliary labels the spectators. At fixed $m$ take the number of active spectator labels from high to low. A matrix unit moving an inactive or vertical spectator label into the active pair increases this number at the input and may now be dropped. The retained action on spectators is therefore just that of $GL_2$ in the active coordinates. Keep the full indicated matrix units on the two active polarizations and the inserted fields. These are the two-row versions of the ordered leading equations. Both the initial grading and the polarizations transform exactly as in the one-row argument since the two rows move independently of the fixed completing row.

Include the determinant contribution in the spectator weight. By restriction and the two additional polarization slots its active $GL_2$ types have the form
$$
                    (\det)^d\operatorname{Sym}^p,\qquad
                     5\le d\le13,\qquad d+p\le14 .                \tag{2}
$$
Indeed restriction of the original weight leaves both rows between five and twelve. Two additional boxes can raise the second row at most to thirteen. Resolve the spectator space also by vertical label count $v=0,1$. For $v=1$ only three squares can occur, and the active polarizations must both be horizontal. Thus there are $3^2\binom43=36$ entries per symmetric monomial. The four-field equations alone give full column rank on these entries.

For $v=0$ there are
$$
              3^2\binom42\,16+2\cdot3\binom43=888
$$
entries per monomial. In addition to the four-field equations use invariance under changing the last frame row by a multiple of row $j=3,4$. Apply the infinitesimal matrix unit $R_{5j}$ to three squares with all upper labels horizontal. Its action on the spectators produces the $v=1$ terms just removed, since it preserves both active gradings. Keep its action on the two active polarizations and the three squares. This gives the additional homogeneous equations. Use also the $3^2\cdot4^2=144$ zero entries per monomial from (1).

The [rank test](two.cpp) gives full column rank for these stacked equations at both [primes](two.log). The leading matrices separate by $m$ since the two-row degree is the sum of the active weights of all inputs including the three fixed fields. Hence full rank on the whole array at fixed (2) implies full rank at each step. The two spectator filtrations and the four-field equations now give $H=0$ after the explicit boundary subtraction. Alternation over the four ordinary arguments and projection on the required auxiliary type commute with the triple restriction, giving an actual primitive. The high slots of the primitive distinguish the cubic and quadratic placements. The remaining [double and single contractions](README.md#removing-the-double-contraction) already use the entire range $5\le\lambda_5\le\lambda_1\le12$.

The rank test uses the same integral relations and signed residual convention as the original test. Before reduction each action expands into single-label replacements or a weight at most thirteen, at most twice. The absolute value of each individual term is bounded by $32\cdot2^4\cdot14^2$ and sparse accumulation reduces modulo the prime after each addition. Run with a C++17 compiler in this directory:
~~~sh
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
python3 -IB triples.py > "$work/relations"
for p in 1009 1013; do
  c++ -std=c++17 -O3 -DPRIME=$p two.cpp -o "$work/check"
  "$work/check" < "$work/relations"
done
~~~
