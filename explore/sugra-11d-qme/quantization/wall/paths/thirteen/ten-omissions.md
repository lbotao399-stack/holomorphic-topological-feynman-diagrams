# The two triple pairs at determinant thirteen

Consider the [no-cycle term](../higher/translation.md#removing-one-column)
in effective degree $Q=31$ and spatial weight $(13,13,13,13,13)$.
We show that one can remove all its leading terms at omission degree
$m\ge10$ using the outgoing equation at $Q=32$. This treats the first
three costs at endpoint excess $\ell=17$, and cost zero at $\ell=18$.

Use the [rectangular differential](../twelve/rectangular.md) on
$W=E\oplus H$, with five spatial directions $E$ and three traceless
colour directions $H$. Write $a$ for the four paired row lengths in
the symmetric algebra of $\Lambda^2 W$. A mark of length $k$ and
endpoint charge $c$ costs $k-c-1$. The omission degree at cost $u$ is
$m=Q+15-2\ell-u$. By the [enumeration](ten-omissions.py) there are
only three groups with $m\ge10$ on the unmarked rectangular cohomology.
All three have $\ell=17$, $m=10$ and two marks with $k-c=2$.
For $a=(11,11,11,11)$ the ordinary one-box ranks are $7,1$ in
dimension eight. The remaining two groups are single lines with
two even-even triples, in shuffle $I=(2,3,4,5,6)$ with positions
numbered from zero. There is no incoming or outgoing term in either
group at fixed cost.

## A third mark

In the cost-three equation retain three marks with $k-c=2$.
As in [the new-mark calculation](../twelve/creation.md#the-component-of-the-differential),
only extraction of two unmarked factors followed by exterior
multiplication can add one mark. Keep the old two triples as
spectators and first take the new mark in $\Lambda^4 W$. Project to
$\Lambda^4 W/\Lambda^4 E$, include this in the full mark, then
multiply the three marks with their exterior signs. We use the
following paired lengths before and after extraction and the
corresponding complementary spatial weights of the marks.
$$
\begin{array}{c|c|c|c}
 a&p&\mu&\nu\\\hline
 (12,11,11,10)&(12,11,10,9)&(2,1,1,1,1)&(3,2,2,1,1)\\
 (12,12,10,10)&(12,12,9,9)&(2,2,2,0,0)&(3,3,3,0,0)
\end{array}
$$
In each case the extraction has nonzero component to the specified
$p$. Indeed, for the skew generators $x_{ij}$ write $\operatorname{Pf}_j$
for the principal Pfaffian on the first $j$ labels. The two highest
vectors are $x_{12}\operatorname{Pf}_6\operatorname{Pf}_8^{10}$ and
$\operatorname{Pf}_4^2\operatorname{Pf}_8^{10}$. The coefficient
in wedge directions $5,6,7,8$ is obtained using
$$
   \partial_{56}\partial_{78}-\partial_{57}\partial_{68}
                                 +\partial_{58}\partial_{67} ,
$$
where the subscripts label skew generators. This is the highest
weight element of $\Lambda^4 W^\vee$, so gives a highest vector of
the paired lengths $p$. Set $x_{12}=x_{34}=x_{56}=x_{78}=1$ and other
independent generators to zero after differentiating. With
$r=a_3-a_4$ in one-based row labels the result is
$$
                 (10+r)10+10+10=130,\ 120
$$
respectively. Complete reducibility gives a split injection on each
indicated source, hence also on rectangular cohomology.

## Projection and multiplication

Before tensoring by either old mark take the full
$GL(E)\times GL(H)$ type of the source rectangular class.
Its colour weight is $\gamma=(17,17,10)$, and its spatial weight
$\alpha$ is the complement of $\mu$ in the tenth determinant.
In the target with unmarked paired lengths $p$, filter $\Lambda^4 W$
by the number of colour entries and take unmarked cohomology first.
For a shuffle $J$ let $(\alpha',\gamma')$ be the
[unmarked weights](../eleven-scalar/#the-rectangular-cohomology)
for $p$. By exterior Pieri, the eight entries of
$(\alpha-\alpha',\gamma-\gamma')$ must be zeros and ones adding to
four. For both rows the sole possibility in degrees nine through
eleven is
$$
           J=I,\qquad (0,0,1,1,1\,;\,0,0,1).
$$
In particular the degree-ten group is already represented on the
triple $\Lambda^3 E\otimes H$ after removing $\Lambda^4 E$.
The removed coefficient has zero degree-ten group in this type, so
the split injection remains injective. The triple is a submodule
with zero rectangular action in the quotient. Its inclusion there
induces an isomorphism on this type in degree ten by the same
filtration. This argument includes the possible corrections from
nonharmonic doubletons or singletons.

In the three-mark target the enumeration has no unmarked cohomology
at omission nine for either $p$. At ten all contributions have
three triples, with multiplicities two and one respectively.
Thus a nonzero product of the triple representatives in unmarked
cohomology remains nonzero in the full target. We check the product
on the spatial and colour factors separately.

Write $z_{ijk}$ for the exterior triples in $\Lambda^3 E$, using
one-based spatial labels. In the two-mark exterior product the two
spatial types $\mu$ both occur in
$\operatorname{Sym}^2(\Lambda^3 E)\otimes\Lambda^2 H$.
Their spatial highest vectors may be taken to be
$$
       z_{123}z_{145}-z_{124}z_{135}+z_{125}z_{134},
       \qquad z_{123}^2 .
$$
Project the three-mark exterior product onto
$\operatorname{Sym}^3(\Lambda^3 E)\otimes\Lambda^3 H$.
The dual of the spatial Pieri inclusion gives the multiplication
map onto type $\nu$. The indicated highest vectors multiply by
$z_{123}$ to nonzero highest vectors of those types. The colour
Pieri map goes from weight $(17,17,10)$ to
$(17,17,9)$ tensored with $H$. After removing the common determinant
power this is the inclusion
$\operatorname{Sym}^7 H^\vee\to\operatorname{Sym}^8 H^\vee\otimes H$
by multiplying by the identity tensor. Both Pieri maps are unique
up to nonzero factors by the preceding type calculation.

For the diagonal $\mathrm{SL}_2$ identify $\Lambda^2 H$ with $H^\vee$
by the invariant volume. Use the trace pairing on $H$ and write
$Q_H(y)$ for its quadratic form on a colour vector $y$. The invariant
with the old two marks takes the value
$Q_H(y)^3\langle y,-\rangle$. The new colour entry in the above
Pieri inclusion is $y$. Exterior multiplication on the three colour
entries therefore gives $Q_H(y)^4$ times the volume. This is nonzero.

Finally the first source cannot contribute to the second target,
since the third paired length would decrease by two, contrary to
exterior Pieri. The equation for the second target kills the second
line, and that for the first target then kills the first. The
lower costs have no classes in the same middle degree. This proves
the stated removal at $m\ge10$. No vanishing for the remaining
omission degrees follows from this calculation.

~~~sh
python3 -IB ten-omissions.py | cmp - ten-omissions.log
~~~
