# Plane degree eleven at weights 72 and 76

Use formal Hamiltonians $L$ on the plane modulo constants, polynomial degree minus two as weight, and $E=-pq$. The calculation gives
$$
 H^{11}(L,E)_w=H^{11}(L,\mathfrak{sl}_2)_w=H^{11}(L)_w=0,
 \qquad w=72,76 .
$$
As at [weights 64 and 68](../plane-witt-64-68/), the Cartan-relative bound implies the quadratics-relative vanishing, and [degree eight](../plane-eight.md) removes the other possible contribution to absolute cohomology.

Write $C_m$ for the associated cochain complex with $m$ transverse inputs of $q$-degree at least two. At the first differential increasing $m$, the bounds on
$$
  H^{10}(C_{m-1})\longrightarrow H^{11}(C_m)\longrightarrow H^{12}(C_{m+1})
$$
are
$$
\begin{array}{cc|rrr}
 w&m& \dim H^{11}(C_m)\ \le & \dim\ker\ \le &
      \operatorname{rank}_{\rm in}\ \ge \\ \hline
72&2&2&0&0\\
  &3&96&3&3\\
  &4&81&5&5\\ \hline
76&2&4&0&0\\
  &3&85&3&3\\
  &4&24&0&0
\end{array}
$$
Every remaining $m$ has $H^{11}(C_m)=0$. Since the composite vanishes, the row in degree eleven is exact.

## Additional positive Witt ranks

Use the [same position parameters and chain maps](../plane-witt-64-68/). The [replay](check.py) extends the positive Witt bracket test through weight $48$ in degrees zero to four. Above weight $44$ all requested middle degrees are at most three. For a coefficient module with at least two variables the polynomial degree is at most $43$, below the radix $44$ in the rank evaluator. The one-variable encoding uses the exponent itself and allows degrees up to $46$.

When a degree-five boundary with nonconstant coefficients can affect the ranks, the parameter $D$ is at most $40$. At bracket weights $35,40$ the source now has up to two dimensions. The replay lifts every basis vector and computes the rank of the induced boundary, including when the latter vanishes. For instance, at weight $76$, a pair and a singleton without tails have $D=40$ and positive Witt degree five. The two basis vectors have images in the two degree-four slots given by the columns of
$$
 \begin{pmatrix}187&208\\151&74\end{pmatrix}
 \pmod {251}.
$$
The determinant is $-17570=-70\cdot251$ and the rank is one. The marked test supplies the missing dimension.

## Marked detection and incoming sources

For the [two-position map](../plane-witt-pair.md) at $m=3$ with two tails the unmarked space after both boundary ranks has upper bound eight at weight $72$ and five at weight $76$. The [verified cycle images](check.log) contribute at least five and two additional independent directions, respectively. At $m=4$, weight $72$, we retain the entire upper bound five from a triple and singleton without tails, at $D=38$. In that row the recorded marked gain zero is a lower bound with no image needed. All other degree-eleven terms are exhausted by the [one-position](../plane-witt-mark.md) or two-position tests.

The preceding marked groups in degree eleven vanish at $m=2$ with at least five tails, at $m=4$ with at least one tail, and at $m=3$ with at least three tails. For the new zero-tail pair and singleton at $m=3$, weight $76$, the replay checks all marked terms with two tails and the two-position term with one tail as well. The one-position term with one tail cannot supply a primitive in active degree two. These are the [cone and filtration tests](../plane-witt-pair.md#detection-and-ranks) at the required preceding degrees.

For the [incoming ranks](../plane-witt-incoming.md), the only degree-ten sources have one position. With $s$ tails and positive Witt degree $q_0$ the contracted dimensions in degrees zero through five are
$$
\begin{array}{cc|rrr|c|rr}
 w&m&s&q_0&D& (N_0,N_1,N_2,N_3,N_4,N_5)&\dim&\text{copies}\\ \hline
72&2&2&4&35&(18,34,29,22,12,0)&3&1\\
  &3&0&5&40&(0,0,0,0,0,1)&1&5\\
76&2&2&4&37&(19,36,31,24,14,1)&3&1
\end{array}
$$
All other positive Witt degrees of these complexes have zero homology by the two adjacent ranks, so Euler characteristic determines the rational dimensions. Degree nine vanishes at both transverse counts. In degree eleven no term with at most two tails at $m=2$ or zero tails at $m=3$, weight $72$, can receive a differential from these sources. They therefore lift independently. The preceding marked groups in degree ten vanish at $m=2$ from three tails on and $m=3$ from one tail on. All incoming classes are detected by the marked map, proving the lower bounds.

Run `python3 -IB check.py | cmp - check.log` in this directory with a C++20 compiler.
