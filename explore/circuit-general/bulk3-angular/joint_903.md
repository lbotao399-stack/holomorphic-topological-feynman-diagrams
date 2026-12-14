# Joint fields for the 25 original graphs

[Reconstruction](joint_903.py) · [Independent signs](joint_903.json) ·
[Four-graph tests](direct_four.md) · [Pair tests](pair_twenty_one.md)

Take the projective directions from the
[three-graph septic calculation](direct_three.md),
the [four-graph elimination](direct_four.md) and the single and
paired tests on the [other 21 graphs](pair_twenty_one.md).
After retaining each irreducible factor once in its calculation,
the joint splitting group is
$$
 S_7^{534}\times S_9^{211}\times S_{10}^{20}
             \times S_{14}^{2}\times S_{26}^{33}\times S_{33}^{103}.
$$

For each distinct polynomial reconstruct its integer coefficients
from the first tensors. In the three-graph sector use one recorded
bare line and label triple per septic. For the four graphs use the
gcd of the three binary resultants, or the cubic and septic
intersection when one quadratic vanishes identically. The other
sector uses the 21 individual elimination polynomials and the
210 two-cubic resultants. The sample on graph 82 uses only the
nonic after removing its rational point.

Evaluate the Legendre symbols of these 903 discriminants at primes
starting at 30011. Skip primes dividing any discriminant. Put one
for a nonsquare and zero for a square. The 903 recorded prime rows
are independent over $\mathbf F_2$. A product of discriminants
that was a rational square would give a column dependence, hence
all 903 square classes are independent. Since each splitting
field has symmetric group of degree at least seven, every
nontrivial Galois quotient has a quadratic quotient. A nontrivial
intersection with the preceding compositum would therefore make
one sign character a product of the preceding signs. Induction
proves the claimed direct product.

## Realization across the two disjoint graph sets

Choose one of the 156 rationally successful triples on graphs
$81,87,112,169$ without supplying any bare rows. Require its
failure on a particular factor of degree $d$ as listed in the
four-graph receipt. On the other 21 graphs prescribe any of the
admissible failure patterns of the pair theorem with parameters
$r,s,\epsilon$. The least degree of a common number field is
$$
                       d\,9^{r+\epsilon}10^s,
$$
and every degree of realization is divisible by it. This minimum
is also attained in a real field. All factors have a real root,
including the even-degree ones by the exact root counts.

Fix the four charges in a failure. The low parts of their
annihilating functionals form a linear space. Every nonzero
member gives a point in the finite obstruction set. Hence this
space has dimension one and the low direction is unique.
Solving the linear equations over the charge field gives that
direction there and therefore a root of the specified factor.
Conversely that root supplies the functional and allows one to choose the
four charges in its own field. On the remaining graphs apply the
matching construction. The two sets of graphs are disjoint and
their point fields have product degree by the joint splitting
group. The same argument works with one of the preceding
three-graph tests and its specified bare value, taking $d=7$.
This does not impose independent charges on two tests using the
same graph.

~~~sh
python3 -B joint_903.py | cmp - joint_903.json
~~~
