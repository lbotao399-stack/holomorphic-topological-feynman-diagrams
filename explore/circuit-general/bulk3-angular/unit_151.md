# A single quadratic measurement on graph 151

[First tensor](current_151.json) · [Quadratic receipt](unit_151.json) ·
[Original transfer](z5_more.py) · [Compressed square](z5_one_unit.py)

On graph 151 the original first tensor has 30 positive and 18
negative entries. Of the 48 readings for balanced basis charges
at sites $8,9,10$ against 11, the 33 independent incidence equations
and the direct edge relation
$$
        8(F_{45}-F_{46})=3K
$$
leave 14 integrations. Here $K$ is the bare integral, $F_{3j+k}$
the integral of the current on edge $j$ at charge $e_k$ injecting
one unit at $8+k$ against 11. Edge 15 runs from 8 to 9.
With unsourced star centres 0 and 5 the integrations give
2,820,642 scalar terms and 164,843 plane rows.

For **every** ordered list of at least two nonzero balanced charges
the original readings span all five formal channels, allowing
repeated labels. For one charge the rank is five off an orbit of
ten projective directions, and four on it. Exactly four of the
directions are real. As in the [other direct squares](z5_end.md)
this is a statement over characteristic zero about coefficient
vectors, without any independence assumption on the periods.

## Chain compression before the forest sum

The square on edge 15 with charge $e_1$ gives
$$
\begin{aligned}
 U={}&\frac{1648462738448969983}{3074947107795763200000}
     -\frac{77820865180118353}{17794832799744000000}\zeta(3)\\
   &-\frac{26333638412479}{5931610933248000}\zeta(5)
     -\frac{546340189}{11769069312000}\zeta(3)^2
     +\frac{11046823}{1186099200}\zeta(7).
\end{aligned}
$$

The [resistance derivative](z5_quadratic.md#resistance-derivative-at-the-original-graph)
uses level nine. Its strictness test finds minimum surplus two
on the 102 proper bridgeless subsets containing the marked chain.
The following rearrangement needs only the chosen quadratic
reading. In a monomial let $p_e$ be the original edge power
including one for the differential, $\alpha_j$ the sum on chain
$j$, and $J$ the chain containing edge 15. In all cases
$p_{15}=5$ and $\alpha_J=7$.

* Retain each two-forest separating the two charged vertices.
  Write $T$ for its edge complement. Group the 2,344 forests
  by the restriction of $T$ to nonsingleton chains. There are
  66 groups. Store in each group the polynomial of omitted counts,
  with coefficient one per forest and exponent $|T\cap j|$
  on chain $j$.
* Separately group the bare monomials by their seven powers on
  nonsingleton chains. There are 94 blocks. In each store the
  signed polynomial with powers
  $\alpha_j-1-\mathbf1_{j=J}$. Multiply each block by the sum of
  the forest polynomials with the following constant multipliers
  for the block and group.

For $h_e=p_e+\mathbf1_{e\in T}-\mathbf1_{e=15}$ the multiplier is
$$
 \frac{4(2\mathbf1_{15\in T}-1)}9
 \prod_{\text{nonsingleton }j}
 \frac{\prod_{e\in j}(h_e-1)!}{(\sum_{e\in j}h_e-1)!}.
$$
Indeed the squared net charge of every retained forest is one.
The product is exactly the share integral, with singleton factors
equal to one. The exponents in the product of the polynomials
add to $\sum_{e\in j}h_e-1$, as required by the chain Jacobian.
The resulting two-star reduction has 418,685 scalar terms and
14,417 plane rows.

## Why this one square suffices

Use the [first-orbit test](one_square.md) with first labels
$0,1,3,7,10$. The affine chart $(a,b,c)=(x,1,y)$ for the
charge $(a,b,c,-a-b-c)$ captures all defects. The maximal minors
give $f(x)=0$ and $y=h(x)$, where $f$ has degree ten. Its reductions
at 113, 47 and 11 have squarefree factor degrees $(10),(1,9)$ and
$(2,3,5)$ respectively, giving the full symmetric group by the
[cycle argument](z5_end.md#joint-galois-group). In the resulting
degree-ten field let $L$ be the alternating cofactors of $K$ and
the first rows on $0,1,3$. They annihilate all first rows.

The [direct square decomposition](z5_end.md#one-coefficient-on-the-defect-orbit)
uses $u=x+1$, $v=h(x)$. After applying $L$, all terms except
$u^2 L\cdot U$ are rational combinations of the coordinates
of $2uvL$ and $v^2L$. Indeed the
[finite evaluation theorem](README.md) on the original graph
already gives rational coefficient rows for the other two
quadratic readings. The coordinates of $L$ have rank four.
The ten unknown coefficients can contribute only in a space
of dimension seven. Adjoining the computed term gives rank eight,
and all coordinates of $u^2L,2uvL,v^2L$ give rank nine.
Nonvanishing therefore holds at every conjugate direction.
The [ordered argument](z5_quadratic.md#reduction-to-the-diagonal-of-the-defect-locus)
then proves the assertion.

## Replay

Use an empty archive root. The last command alone checks an
existing archive against all scalar and plane hashes, reconstructs
the first tensor and verifies the orbit calculation.

~~~sh
archive=$(mktemp -d)
python3 -B z5_more.py 151 --archive "$archive/htf151" | cmp - current_151.json
for worker in scalar angular
do
    python3 -B z5_one_unit.py 151 --archive "$archive" --worker "$worker"
done
python3 -B z5_one_unit.py 151 --archive "$archive" | cmp - unit_151.json
~~~
