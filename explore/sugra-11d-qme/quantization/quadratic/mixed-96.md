# A nonsingular seven-input minor at weight forty-five

In the [integrated positive complex](../../curvature-coupling/fourth-order/STRONG.md) at unit coupling the differential
$$
                     Q:S^7_{55}\longrightarrow S^8_{55}
$$
has rank at least 96. Together with the [character calculation](mixed-relative.md) this gives zero kernel.

Take the ordered momentum lists $p_A$ for bit masks $A$ as in the [weight-thirty-five differential](../../curvature-coupling/fourth-order/SEVEN.md). The indices of the seven input slots run from zero through six. A transverse vector has polarization $u_i$ with $p_i(u_i)=0$ and a two-form has polarization $p_i\wedge\alpha_i$. Use two kinds of columns, specified in the [input file](mixed-96.in).

* For 90 of them take the unnormalized alternating sum over the six vector slots of
  $$
     \det(p_A)\det(p_B)\det(p_C)\det(p_D)
     \det(p_H,\alpha_6)
     \prod_{\substack{0\le i\le5\\\text{vector slots}}}p_{f_i}(u_i).
  $$
  The input row starts with one, followed by $A,B,C,D,f_0,\ldots,f_5,H$.
* For the other six take the unnormalized symmetric sum over all seven form slots of
  $$
        \det(p_A)
        \prod_{\substack{0\le i\le6\\\text{form slots}}}\det(p_{H_i},\alpha_i).
  $$
  The row starts with seven, followed by $A,H_0,\ldots,H_6$.

Each four-bit mask contains the label of its own potential. Thus adding a multiple of the corresponding momentum to the potential does not change either expression. The [evaluator](mixed-96.cpp) checks this and at least two momentum factors in every slot. The total momentum degrees are $30,33$. For $w$ forms and momentum degree $l$, principal weight is $2l-2(7-w)-3w$ in these potential variables, giving $45$ in both cases.

Apply the ten constant-form actions in the same coordinate order as in the cited differential. They anticommute on conserving momenta and their squares are zero. Their product preserves the positive jet cutoffs, raises principal weight by ten and is invariant because the determinant of the two-form representation is one. In particular all columns satisfy every constant-form equation. For each of the 96 rows, fuse two of the seven vector and one form inputs with the [unshuffle signs](../../curvature-coupling/fourth-order/SEVEN.md), then evaluate the ten actions on the fused arguments. The first input block after its size gives eight conserving five-component momenta followed by the seven transverse basis labels and the final potential label offset by five. For the one-form columns the sum over all permutations places the form in each possible slot, with alternating sign only on the six vector positions.

The largest fused momentum entry has absolute value at most twenty. Each determinant expansion has absolute partial sums at most $5!\,20^5<2^{31}$. An operator output receives at most $7\cdot25$ terms bounded by $250\cdot20$ after modular reduction of the preceding step. Each recursive contraction adds at most five products of residues before reduction. The column products are reduced after each determinant.

The [determinants](mixed-96.log) at sizes 32, 64 and 96 modulo $251$ are $31,139,190$ respectively, in both orders of the ten operators. Reversal changes each row by $(-1)^{45}$, so the even-sized minors agree. Nonvanishing of the last one suffices in characteristic zero.

```sh
c++ -std=c++20 -O3 -Wall -Wextra mixed-96.cpp -o /tmp/mixed-96
( /tmp/mixed-96 < mixed-96.in && /tmp/mixed-96 reverse < mixed-96.in ) | cmp - mixed-96.log
```
