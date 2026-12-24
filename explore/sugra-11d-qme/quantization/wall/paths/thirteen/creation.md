# Creation before rectangular cohomology

Take the [translated path calculation](../higher/translation.md#removing-one-column)
at endpoint excess $\ell\ge17$. Write $W=E\oplus H$ for the five spatial
and three colour directions. The omissions of even-even singletons give
ordinary cochains on $\operatorname{Hom}(H,E)$. The unmarked variables are
the even-even doubletons, traceless mixed singletons and lowering variables,
forming $\Lambda^2 W$. We will take the differential making a new mark
before the rectangular differential.

## The filtration

A mark of length $l$ and endpoint charge $c$ has type $t=l-c\ge2$.
Keep terms with at least the prescribed value of
$$
                     \sum_{\mathrm{marks}}(t-2).
$$
Joining two paths adds their types because it removes one odd and one
even end. An even-even singleton has type zero. The other two unmarked
paths have type one. Lowering an end raises the path type by one and
differentiates once in the lowering variables. Thus a join with one old
mark and a type-one path or a lowering on an old mark raises the
filtration by one. Joining two old marks raises it by two.

The preserving differential has precisely two parts.

* Joining with or lowering on an even-even singleton is the ordinary
  [rectangular differential](../eleven-scalar/#the-complex-at-fixed-cost).
* Two unmarked factors create a type-two mark. This is the
  [extraction and wedge](../twelve/creation.md#the-component-of-the-differential)
  of two factors from the symmetric algebra, composed with
  $\Lambda^4 W\to M_2^0\to M_2$ in the [mark sequences](shape.md#the-mark-modules).

In the second part no old mark is contracted. Moving the output past
the old factors has exactly the sign of moving the new odd generator
past them. Both inputs are even. Thus on repeated type-two marks this
is exterior multiplication, including when one extracted factor is a
lowering variable. A common nonzero coefficient is absorbed by rescaling
the new generator. In particular it is the full exterior differential
on all the marks of this type, with the rectangular action commuting
before total signs.

First filter the type-two marks by at most the prescribed number of
mixed scalar quotients $\Lambda^2 E$. Creation lands in $M_2^0$ and
therefore preserves this filtration. At fixed quotient count $r$ the
scalar factor is $\Lambda^r(\Lambda^2 E)$. Resolve the other type-two
marks using
$$
  0\longrightarrow\Lambda^4 E\longrightarrow\Lambda^4 W
                       \longrightarrow M_2^0\longrightarrow0.
$$
The terms have $k$ exterior generators $\Lambda^4 W$ and $j$ symmetric
generators $\Lambda^4 E$ in resolution degree $-j$. The resolution
differential replaces one of the latter with its image among the former.
This anticommutes with creation lifted to the full $\Lambda^4 W$
because both multiply exterior generators. Each is rectangular
equivariant. Projection to the actual complex is a quasi-isomorphism,
as seen by taking resolution homology first at fixed $k+j$. Equivalently
filter by unmarked symmetric degree to remove creation temporarily.
Filter and resolve the other marks as in the [support test](shape.md#the-support-test).
All filtrations are finite at fixed spatial weight and endpoint excess.

On the resolved complex take creation homology first, then rectangular
cohomology, retaining the resolution indices for a subsequent differential.
One can first filter by the sum of the resolution degrees, then by the
ordinary rectangular degree. In particular no omission bound is imposed
on an unresolved term of negative rectangular degree when counting its
resolved replacements.

## A bound for the Pfaffian Koszul homology

Dualize in each finite grading. The creation differential becomes the
Koszul differential on the four-label Pfaffians in
$R=\operatorname{Sym}(\Lambda^2 W^*)$. Write $I$ for their ideal
and $K_\bullet$ for this Koszul complex. Use partitions on $W^*$.
Every partition $F$ occurring in $H_k(K_\bullet)$ has
$$
                  \sum_{i=3}^8 F_i\le8k                         \tag{1}
$$
with row numbers starting at one in this formula.

To prove the bound, give the skew generator $p_{ij}$, $i<j$, weight
$(j-i)^2$. On $i<j<l<m$ the largest term in the Pfaffian is
$p_{im}p_{jl}$. Monomials avoiding these nested pairs are the products
whose two rows are both weakly increasing after sorting the columns.
They span the quotient by decreasing weight. Under
$p_{ij}\mapsto x_i y_j-x_j y_i$ their leading diagonal monomials are
distinct, since the sorted two rows can be recovered from the exponents.
This proves independence, the stated monomial degeneration and the
two-row description $R_d/I_d=S_{(d,d)}W^*$.

In polynomial degree, the Taylor resolution of the initial ideal's
quotient has shifts at most $2i$ in homological degree $i$. Indeed
each shift is the degree of a least common multiple of $i$ quadratic
monomials. The same bound holds for
$\operatorname{Tor}^R_i(R/I,\mathbb C)$ by filtering the ordinary
variable Koszul complex of $R/I$ with the indicated weights.
Consequently its partitions have at most $4i$ boxes.

Tensor a minimal equivariant free resolution of $R/I$ with $K_\bullet$.
Taking Koszul homology first gives
$$
 E^2_{p,q}=\operatorname{Tor}^R_p(R/I,H_q(K_\bullet))
   \ \Longrightarrow\
 (R/I)\otimes\Lambda^{p+q}(\Lambda^4 W^*) .
$$
The other order gives the right hand side because all Pfaffians vanish
modulo $I$. Also $I$ annihilates Koszul homology by the exterior
multiplication homotopies. Hence $E^2_{0,k}=H_k(K_\bullet)$.
Its surviving quotient has at most $4k$ boxes below row two by Pieri.
There is no outgoing differential. For $i\ge2$ the incoming source is
a subquotient of
$$
   \operatorname{Tor}^R_i(R/I,\mathbb C)\otimes H_{k-i+1}(K_\bullet)
$$
by minimality of the resolution. Each partition in the tensor product
contains a partition of the second factor and adds at most $4i$ boxes
in total. Induction bounds its boxes below row two by
$8(k-i+1)+4i\le8k$. This proves (1) including $k=0$. Dualizing back
gives the same partitions on $W$.

## Finite support

For a translation generator weight $w$ use
$N=w_1$ and $\tau=(N-w_5,\ldots,N-w_1)$. Let $T$ be the list of marks
of types at least three. For one of their [resolved terms](shape.md#the-support-test)
write $v$ for the spatial factors, $M$ for the full exterior powers on
$W$, and $z$ for the omission shift. Here $z\le0$ since no positive
shift occurs above type two in five dimensions. Let $L$ be the number
of boxes in $M$ and $b_0$ the number of exterior columns, both counted
with repetitions.

At effective gauge degree $Q$ the rectangular degree $m$ and unmarked
symmetric degree $A$ are
$$
\begin{aligned}
 m &=Q+15-2\ell-\sum_{t\in T}(t-1)+z-r-k,\\
 A &=|w|-\ell-\sum_{t\in T}t-2(r+k+j).
\end{aligned}                                                     \tag{2}
$$
Indeed the $j$ kernels also cost one each before resolution, which
cancels their shift $+j$ in $m$. Only $0\le m\le15$ and $A\ge0$ are
needed. In particular $j$ may exceed $m$.

For an eight-row partition $F$ at creation homology tensored with $M$,
$$
\begin{gathered}
 |F|=2A+4k+L,\qquad \sum_{i=3}^8F_i\le8k+L,\\
 F_{2i-1}-F_{2i}\le k+b_0,\qquad
 \sum_{i=1}^4(F_{2i-1}-F_{2i})\le4k+L .
\end{gathered}
$$
The last bounds follow already on cochains by adding the $k+b_0$
vertical strips to the paired rows of $\operatorname{Sym}^A(\Lambda^2 W)$.

Take a spatial summand $S_\sigma E$ of
$$
 S_\tau E\otimes\operatorname{Sym}^j(\Lambda^4 E)
       \otimes\Lambda^r(\Lambda^2 E)\otimes v .
$$
Return to positions starting at zero. The [shuffle formula](shape.md#the-support-test)
for $I$ of length $m$ gives
$$
 F_{I_i}=\alpha_i+I_i-i,\qquad \alpha_i=N-3-\sigma_{4-i}.
$$
The selected sum is $|w|-15-4j-2r-|v|+m$. Before computing the spatial
product one has $\alpha_i\le w_i-3$ and, for $i\ge1$,
$\alpha_i\le w_{i-1}-3-j$. The latter follows from
$\operatorname{Sym}^j(\Lambda^4 E)=(\det E)^j\otimes\operatorname{Sym}^j E^*$
by horizontal Pieri in the reverse direction, since
$\sigma_a\ge\tau_{a+1}+j$ for $a<4$. The last selected row is nonnegative,
hence $j\le N$.

The [enumeration](support.py) bounds all later rows by preceding rows
and uses the pair gap for the first row if $I_0=1$. In particular
$m<10$ forces $I_0\le1$. At $m<5$ one has $I_0=0$ and
$I_1\le1+\lfloor m/4\rfloor$, so the first row is at most $N-3$
and every row after the first two is at most
$N-3-j+\lfloor m/4\rfloor$. The remaining tests use the full spatial
product, enumerate the three complementary rows in order, and require
a colour invariant after the Kostant shifts. All are necessary conditions.
For instance the scalar $(Q,w)=(31,(13^5))$ gives no term. The
[separate scalar calculation](scalar.md) uses the opposite order
of the two differentials.
