# The boundary equation on every four-plane

Use the covectors $D_i$ of [(2) and (3)](README.md#scalar-equations-and-the-recovered-third-primitive) and the same scaling for $B$. The [eleven-input scalar](eleventh.md) satisfies
$$
  D_i^{(2)}(L_{11})+D_i^{(3)}(J,B)-\tfrac12D_i^{(3)}(K,K)
     = \text{a common covector}+\text{a scalar multiple of }p_i
$$
on all balanced twelve-momentum lists in four dimensions. This proves existence and uniqueness of the scalar solving the restricted equation. It leaves the extension to all five-dimensional symbols open.

## Removing the terms of order one

Use the very same symmetric determinant sum for $L_{11}$ before imposing total momentum. Write $F_i=L_{11}(p_{\widehat i})$ on the eleven unmerged slots. In (2), for $j\ne i$, the only term outside the square of the ideal of $p_j$ is the merge with $j$. Modulo that square this term is $p_j F_j$.

For the distinguished position $i$, expand (2) modulo the square of the ideal of $p_i$. The first contribution is $-p_i F_i$ by balance. For the second, pair with an arbitrary tangent vector $u$. Under the map $q\mapsto q+tq(u)p_i$ on covectors the determinant is $1+t p_i(u)$. The eight determinants in each summand give
$$
 \sum_{\substack{j\ne i\\\text{positions}}}
 p_j(u)\,\partial_{p_j}[p_i] F_i
 =\left.\frac{d}{dt}\right|_{0}(1+t p_i(u))^8 F_i
 =8p_i(u)F_i,
$$
where the derivative in slot $j$ has direction $p_i$. Consequently
$$
 D_i^{(2)}(L_{11})
 -\sum_{\substack{j\\\text{positions}}} p_j F_j
 -6p_i F_i
$$
vanishes to order at least two in every slot. The two subtractions leave every wave value unchanged. For (3) the same vanishing already holds. In the $J$ factor use the determinant on its four external momenta. Every external momentum in $B$ and $K$ already occurs at least twice.

## Dimension of the quotient

Regard the full list as one covector polynomial distinguished at slot $i$, symmetric in the other eleven. Its degree is $33$ and its transformation is the covector representation times the eighth determinant power. Use the [depth and total momentum argument](README.md#ward-equations-on-the-restricted-interaction) for the product of the individual squared ideals. It applies verbatim to a first power in the distinguished slot as well, since that ideal also has depth one. Hence imposing balance multiplies the character by $\prod_{r=1}^4(1-x_r)$. Write $H$ for the one-slot character starting in degree two, and $H_1$ for the one starting in degree one.

| Subspace | Character before balance | Weight extracted after balance | Multiplicity |
|---|---|---|---:|
| All lists | $H\,\mathrm{Sym}^{11}H$ | $(9,8,8,8)$ | $5406$ |
| Multiples of $p_i$ | $H_1\,\mathrm{Sym}^{11}H$ | $(8,8,8,8)$ | $1033$ |
| Common covectors | $\mathrm{Sym}^{12}H$ | $(9,8,8,8)$ | $544$ |

The line subspace embeds by multiplying the distinguished scalar by $p_i$. A list common to every slot and parallel to every momentum is zero on the open set with two independent momenta, hence zero identically. Both subspaces are killed by the tests. Newton recurrence and Weyl alternation in [separate.py](separate.py) give
$$
  5406-1033-544=3829 .
$$
The cutoff $12$ in each variable includes every alternation shift. All character entries use arbitrary precision integers.

## A separating minor

The [stored columns](separate.json) are genuine lists in the first row of the table. Put the distinguished momentum in position zero. Multiply the momentum in position one by eight determinants. The first four masks select slots in $(0,1,2,3,4,5,6)$, the last four in $(0,1,2,7,8,9,10,11)$. Bit zero selects the first position and each determinant respects the displayed order. Sum over all permutations of positions one through eleven. The replay checks the powers in every slot, including the momentum outside the determinants. The two ordered anchors and the split into four and five give $11\cdot10\binom94\,4!\,5!=11!$ terms per column and distinguished slot.

Use the first $121$ configurations of [eleventh.py](eleventh.py) generated from seeds $1112$ through $1232$. In each configuration take the first coordinate pair where $p_0,p_1$ have nonzero minor modulo $127$. On this pair solve for the multiples of $p_0,p_1$ that make the two responses equal. Take the adjusted zeroth covector on all coordinates as the common one and subtract it from each response. Wedge the remainder with the momentum at each slot. The zeroth response contributes zero. At slot one retain the two wedge entries with a fixed nonzero coordinate in the chosen pair and each coordinate outside it. For the other ten slots retain the three entries using the first nonzero coordinate. This gives $2+10\cdot3=32$ rows per configuration. All denominators are units modulo $127$.

With the stored row order the [integer elimination](separate.cpp) gives
$$
  \det(\text{selected }3829\text{ rows and columns})\equiv 30\pmod{127}.
$$
The characteristic-zero test therefore has full rank on the quotient. It suffices to test any such list at these configurations. A finite set of equalities by itself would not imply this conclusion.

Finally [the exact replay](separate.log) checks all $72$ wedged coordinates per configuration over the rationals on these $121$ lists and $39$ more. This kills the displayed difference in the quotient, hence on every allowed four-plane input.

## Replay

Run here using Python, NumPy, python-flint and Clang.

```sh
python3 -IB separate.py | cmp - separate.log
```

In the modular evaluator each signed minor or reduced partial sum has absolute value at most $63$. A pair product is bounded by $3969$ and a sum of four-factor products by $120\cdot63^4<2^{31}$. For a fixed outside momentum there are $10\binom94=1260$ products of reduced partial sums, bounded in total by $1260\cdot3969<2^{31}$. Gaussian elimination uses entries from $0$ to $126$ and an intermediate bounded by $126+126^2<2^{15}$. Only the separating minor uses modular arithmetic.
