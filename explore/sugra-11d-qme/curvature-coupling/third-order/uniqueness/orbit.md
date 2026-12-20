# Reduction of the strict eleven-dimensional obstruction to two brackets

Use the [positive-jet Laurent filtration](positive.md) at nonzero cubic
coupling, with principal weight fifteen. In the row $C_{m,b}$, $m$
counts positive jets and $b$ counts symmetric constant-form operators.
The translations have already been removed by total momentum. Write
$C_{m,0}/D C_{m,1}$ for the quotient by the [constant-form
map](positive.md#reverse-the-order-of-the-two-koszul-calculations).
Then $H^{15}(E(5|10))_{15}$ is the middle cohomology of
$$
 C_{9,0}/D C_{9,1}
 \longrightarrow C_{10,0}/D C_{10,1}
 \longrightarrow C_{11,0}/D C_{11,1},
 \qquad
 431\longrightarrow1055\longrightarrow1442 .                 \tag{1}
$$
The numbers are dimensions. Both arrows are induced by the ordinary
positive-jet bracket. In particular the upper bound falls from
$29\,094$ to $1\,055$. If their ranks add to $1\,054$, the
[nonzero cycle](../../../collaboration/current_complex/README.md#nonzero-absolute-arity-fifteen-projection)
determines the entire strict obstruction. By the
[constant-form comparison](../constant-forms/tower/README.md)
this would give the calibrated cancellation modulo unrestricted
strict local boundaries, assuming consistency of the graph sum.

The [two minors](brackets/) give the required ranks $355,699$.
In particular the remaining dimension is exactly one.

## Dual complex at fixed length

Dualize the balanced row. A test is a graded symmetric product of $m$
jets, odd divergence-free vectors $X_j$ of order $j\ge2$ and even
closed two-forms $F_j$ of order $j\ge1$. Use the joint translation
kernel, with derivatives into lower orders discarded. For $x$ a
constant two-form, $L_x$ is the action by its bracket on each slot
with the same truncation. These actions are well-defined on the
quotient by translations, linear vectors and constant forms, since
the discarded subspace is stable under translations and every $L_x$.
Use the special-linear invariants of the polynomial complex with
differential $L_x$. Polynomial degree $b$ pairs with the symmetric
factor in $C_{m,b}$ by differential pairing. Jet weight $w$ counts
$2j-2$ for a vector and $2j-1$ for a form. The grading is
$$
 d=m-b,\qquad w+b=15 .
$$
This complex is the dual of the full row including its endpoint at
$b=0$. We compute **positive** $b$ by restriction away from $x=0$.
Indeed origin supports of this free polynomial complex are computed
by the all-negative Laurent row in Čech degree ten. At exponent
$-10-k$, $k\ge0$, their total degree is $m+k$. The restriction is
therefore an isomorphism for $d<m$, since both support degrees
$d,d-1$ vanish. For localizations one grades the sheaf complex by
$m+w$ and then takes the indicated scaling character, as in the
[chain comparison](../constant-forms/tower/README.md#3-the-punctured-auxiliary-space).
In particular one does not localize a single homogeneous piece.

Restore translations by the five exterior variables $\tau^i$ of that
comparison. With $t_i$ the corresponding translation basis and
$v=*(x\wedge x)/2$, use
$$
 L_x+\tau^i L_{t_i}+v^i\partial_{\tau^i},\qquad
 d=m-b-j,\quad w+b+2j=15
$$
in exterior degree $j$, before the Čech shift. Here $\tau^i$ carries
the basis label dual to $t_i$. Equivalently the transport term is the
canonical pairing of the exterior variable with the translation action.
The anticommutator of transport and contraction cancels $L_x^2=-L_v$. Taking transport first recovers the
joint translation kernel by [momentum depth](positive.md), since
$m\ge8$. On the sheaf complex filter by $m+w+2j$, equivalently by $15-b$
at the chosen character. Its range in fixed sheaf degree is bounded
by the exterior range. The polynomial degree
increments for the three terms are $1,0,2$.

Where $v\ne0$ multiply by an exterior coordinate divided by the
corresponding nonzero entry of $v$ to contract. On the remaining
nonzero decomposable orbit let $P$ be the image two-plane in the
covector space $W$, and $N=W/P$. The five quadrics are locally
three regular coordinates and two zeros by skew block elimination.
Project out the three regular exterior variables and set their
coordinates to zero. This is a chain map. It is a quasi-isomorphism
by the filtration grading $m+w$, taking the quadratic
contraction first. Indeed $m+w+j$ is the sheaf degree, the exterior
range is bounded, and the other terms lower $m+w$ by one or two.
The remaining two exterior variables span $P$ on the orbit.
The reduced complex has $L_x$ and planar transport. All homology
sheaves are annihilated by the equations of the orbit since
multiplication by $v^i$ is null-homotopic.

## The linear normal fields survive

Fix $x=dp\wedge dq$ and complementary coordinates $r_1,r_2,r_3$.
In the untruncated [one-slot contraction](../constant-forms/tower/README.md#the-chain-differential-at-fixed-decomposable-form)
the only homology consists of planar Hamiltonian fields. On the
positive quotient it consists of

* odd planar Hamiltonian fields with Hamiltonians homogeneous of
  degrees $k+2$, $k\ge1$,
* even first form jets identified by $F_1\mapsto *(x\wedge F_1)$
  with linear divergence-free normal fields.

Indeed the missing vector target for $F_1$ is exactly the change
from the untruncated computation in positive weights. A normal
linear field with zero divergence is obtained by taking a transverse
primitive of its contraction with transverse volume and using the
full exterior derivative of that primitive. Two lifts differ by
$L_x$ of a quadratic vector, by the same calculation for closed
forms with no two-normal component. Derivatives of these $F_1$
lifts are discarded. Planar translations act on the Hamiltonians
by ordinary differentiation with degrees below three discarded.
Choosing linear lifts therefore gives an actual translation-stable
set of representatives. Taking products and filtering by remaining
exterior degree proves that the local homology is computed by planar
transport on these representatives.

The stabilizer has Levi group $SL(P)\times SL(N)$ and additive
radical $U=\operatorname{Hom}(N,P)$. The linear normal fields
are $\mathfrak{sl}(N)\oplus U$ with shear action $A\mapsto hA$
from the first summand to the second for $h\in U$, zero on the
second. This follows by commutation with the linear shear in
covector coordinates. On planar Hamiltonians a shear adds only
a normal field of order at least two, an $L_x$ boundary.

To track the splitting over different charts, take the term of
exterior degree zero on the orbit and pass to $L_x$ homology.
This is intrinsic because all the quadrics vanish there. Its image
is the joint planar translation kernel just calculated, and it is
onto by the chosen representatives. Its kernel has precisely the
positive exterior contributions as a Levi representation, by the
same local calculation. Thus we may use the actual shear action
on the degree-zero quotient and bound the kernel separately.
No shear-equivariant choice of representatives is assumed.

## Counting the orbit terms

Let $n$ count planar Hamiltonians, $r$ their total $k$, and let $u,c$
count even $U,\mathfrak{sl}(N)$ letters respectively. Thus $m=n+u+c$.
Here $j$ is the remaining exterior degree and $a$ is base cohomology
degree. The latter is computed on the stabilizer by the
[derived invariant calculation](../constant-forms/tate.md#3-weight-and-depth-tools)
with factor $\Lambda^a U^*$. Use $b$ for the **target** polynomial
degree before restriction. The sheaf degree and compensated scaling
give
$$
 2r+u+c+j-a=15-b,\qquad
 3(r+j)+u-a=18 .
$$
Indeed compensate the scaling by weights $1/2,-1/3$ on $P,N$.
A planar term contributes $5k/2$, each exterior direction $5/2$,
the mixed linear normal field $5/6$, the traceless normal block
zero and each shear cochain $-5/6$. Thus
$$
 a=u+3c-9-3j+3b,\qquad r=b+3-2j+c .                         \tag{2}
$$

In each planar slot the dual polynomial module is the ideal of
terms of degree at least three in two momentum variables. It has
depth one, with four cubic generators and three linear relations
among them, of total degree four. The same independent-momentum
argument as for five translations gives depth two as soon as
$n\ge2$. For $n=1$ the only extra transport group is at $j=1,r=1$,
the three relations transforming as $\operatorname{Sym}^2P$.
Indeed the resolution has the adjacent monomial relations and
no further syzygies. For $n=0$ the full $\Lambda^j P$ remains at
$r=0$. For $8\le m\le15$ and $0\le b\le15-m$ all these $j>0$
possibilities in (2) have zero Levi invariants, checked before
taking shear cohomology. Therefore the kernel from the preceding
paragraph contributes nothing in the stated degrees. Where an
exact multiplicity on the quotient is used one must also exclude
a connecting homomorphism to the kernel in degree $a+1$. This
has target $b+1$ in (2). For $8\le m\le10$ these kernel terms
are absent throughout the needed range.

At $j=0$ use the exterior character on
$\bigoplus_{k\ge1}\operatorname{Sym}^{k+2}P$ in length $n$ and
weight $r$. Subtract the character at $r-1$ multiplied by $P$
and add the one at $r-2$. For $n=1,r=2$ add back the three
relations. This gives the joint translation kernel by Koszul
exactness. There is no $n=0$ term since $r=b+3+c>0$.
It remains to tensor with
$$
 \operatorname{Sym}^u U\otimes
 \operatorname{Sym}^c\mathfrak{sl}(N)\otimes\Lambda^a U^*
$$
and compute the shear cohomology. The shear differential changes
$(u,c,a)$ by $(1,-1,1)$ and acts trivially on the planar factor.

The [integer calculation](orbit.py) uses the two torus weights
$1,-1$ for $P$ and $(1,0),(0,1),(-1,-1)$ for $N$. Multiply by
one minus each positive-root monomial to read highest multiplicities
on the negative chamber. For each matching planar highest weight,
restrict to its weight and normal weight zero. Stack the three
simple raising maps above the shear differential. The extra rank
over the raising maps alone is the rank on their joint kernel.
The latter kernel dimension is checked against the character.
Use traceless matrix units obtained by subtracting one third
of the trace times the identity, omitting the last diagonal unit.
For a shear multiply the differential by three to clear that
denominator. In a basis of $U$, its dual exterior factor is
inserted on the left, with the sorting sign. Elimination uses
integer cross multiplication and common divisor removal.

Here are all surviving terms for $b>0$ on the sheaf cohomology
page. Each has multiplicity one.

| $m$ | $b$ | $n$ | $u$ | $c$ | $a$ | $r$ |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 1 | 3 | 4 | 1 | 1 | 5 |
| 8 | 1 | 4 | 0 | 4 | 6 | 8 |
| 8 | 2 | 4 | 3 | 1 | 3 | 6 |
| 8 | 2 | 5 | 2 | 1 | 2 | 6 |
| 9 | 1 | 3 | 5 | 1 | 2 | 5 |
| 9 | 1 | 4 | 4 | 1 | 1 | 5 |
| 9 | 2 | 5 | 3 | 1 | 3 | 6 |
| 10 | 1 | 4 | 5 | 1 | 2 | 5 |

A higher differential raises $b$ by one and $a$ by at least two.
At $m=8$ the only surviving orbit term at $b=0$ has $a=6$.
At $m=9,10$ there is none at $b=0,a=0$. Hence no differential
from $b=0$ reaches this table. All higher changes within it
cancel in the alternating sum at fixed $m$. At $m=10$ the
single term survives. This last check uses all $b>0$ on the
puncture, including degrees beyond the affine row. Those degrees
already have zero hyperhomology by the support isomorphism.
In particular the $b=2$ page at $m=10$ was checked directly.

## Return to the bracket

The [replay](orbit.json) recomputes the original balanced
dimensions and adds the positive-degree correction just found.

| $m$ | Alternating sum from $b=0$ | Quotient at $b=0$ | Rank from $b=1$ |
|---:|---:|---:|---:|
| 8 | 83 | 83 | 4,704 |
| 9 | 430 | 431 | 9,772 |
| 10 | 1,054 | 1,055 | 11,752 |
| 11 | 1,442 | 1,442 | 8,515 |
| 12 | 1,185 | 1,185 | 3,662 |
| 13 | 579 | 579 | 855 |
| 14 | 157 | 157 | 83 |
| 15 | 20 | 20 | 0 |

In the original filtration by $m$, ordinary degree is $m+5-b$.
Thus at fifteen only $(10,0)$ remains, since $(11,1)$ and
$(12,2)$ vanished. A differential raising $m$ by $l$ raises $b$
by $l-1$. For $l\ge2$ there is no incoming source at $b\ge0$,
and all possible targets at $m\ge12,b>0$ have vanished.
The first differential is computed on the representative with
all five translations and the simple inverse product of the ten
constant-form coordinates. Transport into an extra translation
vanishes. Multiplication by any constant-form coordinate kills
this Laurent coefficient. This leaves exactly the bracket on
positive jets, proving (1) by the
[absolute comparison](relative12/README.md).

Equivalently in the unbalanced spaces at $m=10,11$ the dimensions
are $17\,131,11\,634$, by the [character table](bounds.json).
Take the combined ranks there of total derivatives, constant-form
images and positive brackets from the preceding length. The first
two images together have ranks $16\,076,10\,192$. Thus uniqueness
is equivalent to the two **combined** ranks summing to
$16\,076+10\,192+1\,054=27\,322$.

~~~sh
python3 -B orbit.py | cmp - orbit.json
~~~
