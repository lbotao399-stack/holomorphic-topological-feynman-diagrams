# Pure trace relations at determinant thirteen

Take the [orthogonal evaluation kernel](../) $K$ in dimension sixteen
with differential $d=d_g+d_X$ given by gauge splitting and vector
transport. At $h$ vector arguments take integrated spatial degree $65+h$.
For a degree-thirty-one cochain $R$ in $K$ one has
$$
    dR=0\quad(h\le6)
        \quad\Longrightarrow\quad
    R=dY\quad(h\le5)
$$
for some degree-thirty cochain $Y$ in $K$. This compares a closed formal
lift with its evaluation. It requires the outgoing equation of the
actual source through six.

## The 64 positions

Use the [two-copy resolution](../higher/cycles.md) with first complex
$G$ and cyclic complex $V$. Filter by at least the prescribed number of
second-copy factors. At fixed count take gauge cohomology and then
transport. The coefficients before integration are
$$
 H^Q(G)\otimes\operatorname{Sym}^s H^2(V)
         \otimes\operatorname{Sym}^r H^4(V),
 \qquad Q+h+2s+4r=31,\qquad Q\ge19.
$$
The currents are respectively a closed two-form $D$ and a closed
four-form $C_4$, with their full jets. The lower bound on $Q$ is
the [endpoint bound](../README.md#width-on-five-derivative-directions).
The [translation comparison](../higher/translation.md#range-of-the-comparison)
covers $Q\le32$ by lifting with zero exterior translation slots.

Use the [transport test](../twelve/transport.md#up-to-five-vectors)
with determinant thirteen. Eliminate translations on $H^Q(G)$ and
filter by generator degree. A generator type is a partition $w$ in
the quotient of this coefficient by translations. Nonlinear fields
act on the currents only. For necessary conditions freeze the current
jets by their derivative filtration as well.

For each $h$ use the passive strict cohomology weights of degrees
$h,h-3,h-5$ when nonnegative. The latter two allow the linear Lie
algebra classes. The [marked tests](../twelve/transport.md#one-further-row-of-the-marked-vector-calculation)
cover the needed width thirteen. From complementary weights in the
thirteenth determinant remove a column of size $j-1$ and a nonempty
horizontal strip for each $j$-form by the potential presentation.
For $Q\le27$ intersect with the [paired-row support](../eleven-scalar/hooks.md#highest-coefficients-with-a-spectator)
at width $13+h$. The omission degree is at most $Q-19\le8$,
so the first selected row index is still at most one. Impose
$|w|\ge Q$ and the [bounds through degree twenty-one](../twelve/transport.md#six-through-eight-vectors).

At $h=0$ with only the two-form current or only one four-form,
straightening reduces to constant tensors as in the [preceding
calculation](../twelve/transport.md#up-to-five-vectors).
At $h=1,2$ with only the two-form current, the [rank-four
contraction](../marked-scaling.md#point-assertion) removes $w_1<13$.
A tensor of width $w_1$ has at most that many vertical slots by its
exterior columns. With $b$ vertical slots and $a$ vertical ghosts the
base weight is $130+10a-10b>0$. Neither refinement is used at five
vectors.

Apply the [Pfaffian and rectangular test](creation.md). The
[enumeration](support.py) tests 3,652 distinct pairs $(Q,w)$.
Counting generator types separately at each position gives these
[totals](support.log).

| $h$ | Positions $(Q,s,r)$ | Before | After |
|---:|---:|---:|---:|
| 0 | 16 | 176 | 2 |
| 1 | 12 | 1,537 | 0 |
| 2 | 12 | 1,253 | 1 |
| 3 | 9 | 1,252 | 3 |
| 4 | 9 | 417 | 2 |
| 5 | 6 | 58 | 0 |

The surviving list is
$$
\begin{array}{c|c|l}
h&(Q,s,r)&w\\\hline
0&(19,4,1)&(4,4,4,4,3),\ (5,5,3,3,3)\\
2&(19,3,1)&(5,5,3,3,3)\\
3&(20,4,0)&(5,4,4,4,4),\ (5,5,4,4,3),\ (5,5,4,4,4)\\
4&(19,4,0)&(4,4,4,4,3),\ (5,5,3,3,3).
\end{array}
$$

## Mixed currents

At $h=0,2$ retain the full two-form action and filter by the four-form
Taylor order $d$. Write $C_4=\iota_Y\Omega$ with volume $\Omega$ and
divergence-free vector $Y$. The strip of length $d$ fits in the twelfth
determinant with $h+1$ boxes added for the upper vector slots, hence
$d\le13+h$. At each prescribed $d$ the four-form is now passive.
The [rank-four stabilizer test](../four-spin/stabilizer.md#the-stabilizer)
has excess
$$
              65-|w|-2s-4-d=34+h-d\ge21 .
$$
Up to excess 31 the [degree-two ranks](../four-spin/stabilizer.md#the-finite-test)
apply to every passive type and also give vanishing in lower degrees.
Above 31 one has $d\le4$. The total passive width is then at most
$5+1+d\le10$, using the four-form and its $d$ derivatives, so the
base contraction applies. Restriction to rank four is injective in
both degrees by codimension three.

## Four closed two-forms

At $h=3,4$ the linear degree-three class would multiply transport in
degree zero or one. This vanishes by the same rank-four contraction
since $w_1\le5$. In the relative calculation the middle passive
cohomology is confined to the quadratic row by the marked tests.
Polarize the four currents and take the
[quadratic action](../four-spin/labelled/#the-quadratic-complex)
on one label first, filtering by the sum of the other three orders.

Let $K_j^*$ be the dual quadratic bracket kernel in degree $j$ and
$T_m$ the closed two-form symbol with $m-1$ extra derivatives, $T_0=0$.
Test each type $v$ in the middle term of
$$
 K_{h-1}^*\otimes T_{m+1}\longrightarrow K_h^*\otimes T_m
                 \longrightarrow K_{h+1}^*\otimes T_{m-1}.
$$
The target after all four labels is
$\tau=(13-w_5,\ldots,13-w_1)$. Necessarily $v\subset\tau$,
$|\tau|-|v|\ge6$ and, numbering from one,
$$
              \sum_{i=1}^2\max(0,\tau_{i+3}-v_i)\le3 .
$$
Three horizontal strips alone require $\tau_{i+3}\le v_i$, and the
three accompanying boxes supply at most three exceptions counted
with multiplicity. The first strip has $m\le10-u_5$ on a type $u$
in $K_h^*$, by interlacing and $\tau_1\le10$.

The [ranks](forms.log) under these necessary conditions are

| $h$ | Blocks | Incoming | Middle | Outgoing |
|---:|---:|---:|---:|---:|
| 3 | 104 | 6 | 261 | 255 |
| 4 | 464 | 255 | 4,169 | 3,914 |

The [calculation](forms.py) checks zero compositions and the rank
equality separately on every weight, using the
[rational quadratic products](../../../odd/sextic/replay.py) in
reduction. Both primes exceed the tensor degrees including dual slots
replaced by exterior fourth powers. The projections split over the
corresponding local rings as in the [labelled calculation](../four-spin/labelled/#ranks).
The two rank bounds therefore suffice in characteristic zero. The
first label already removes all middle terms. Undo the filtration and
average over the four labels. This proves the required transport
vanishing on every gauge page of fixed second-copy count.

## Closing at six vectors

At five vectors the test with **all** currents passive already vanishes
for every type. We give the consequence for the connecting maps of
the cycle filtration.

At the point write $A$ for the two-copy resolution, with gauge
differential including both Koszul multiplications. Let $A_{<c}$
be the quotient by second-copy counts at least $c$ and $A_c$ the
graded piece of count $c$. The point cohomologies in degree 26 of
$A$ and $A_{<c}$ have filtrations by subquotients of the displayed
coefficients with $h=5$. These filtrations and all connecting maps
commute with the translations and auxiliary adjoint projective
operators. Indeed both operators are derivations preserving the
counts and commute with gauge differentials. On cochains they are
adjoint in the [projective inner product](../higher/cycles.md#a-resolution-with-two-copies-of-the-cycles).
On cohomology the same holds by orthogonal representatives.
Consequently images and kernels stable under both operators split
orthogonally over translations. The commutator estimate applies
unchanged since $K$ alone has at least seventeen derivatives.
Integration with vector spectators is exact on these sequences,
and all the coefficients are free over translations.

In particular the generator types of a subquotient are bounded by
those of the corresponding graded pieces. For a piece $H^Q(G)$
tensored with currents, moving derivatives from $H^Q(G)$ to the
currents gives its translation generators tensored with all current
jets as linear representations. Thus the passive five-vector
vanishing applies to $H^{26}(A)$ and to the image $I_c$ of the
point connecting map
$$
 \partial_c\colon H^{26}(A_{<c})\longrightarrow H^{27}(A_c)
$$
from $0\to A_c\to A_{<c+1}\to A_{<c}\to0$. Indeed one may filter
by generator degree on each such coefficient directly. Transport
is natural on the connecting map up to the total sign. No splitting
equivariant under nonlinear fields is needed.

Lift the class of $R$ to $A$ in the quotient through six vectors,
as in the [augmentation argument](../eleven-gluing.md#order-of-the-filtrations).
Proceed by increasing second-copy count, removing vector degrees
through four at each count. Suppose these degrees have been removed
in $A_{<c}$. At count $c$ and the lowest remaining $h\le3$, the
gauge class is transport closed by the equation at $h+1$. Lift its
transport primitive by a gauge cocycle, subtract the total differential,
then remove the resulting gauge boundary. At $h=0$ one needs just the
gauge boundary since the transport group is zero.

Let $B$ now denote the count-$c$ four-vector entry and $P$ the
five-vector entry in $A_{<c}$. Both give gauge classes in their
respective quotients. The equation at five reads
$$
                 d_X[B]=-\partial_c[P].
$$
The right side is transport closed in $I_c$ because its inclusion
after integration with six vector slots is injective. By the passive
vanishing, choose a four-vector class $D$ in $H^{26}(A_{<c})$ with
$d_X\partial_c D=d_X[B]$. First take a primitive in $I_c$ and then
lift it by the integrated surjection. Lift a gauge-cocycle representative
of $D$ to the resolution and subtract its total differential. This
leaves all earlier counts unchanged through four and changes $[B]$ to
$[B]-\partial_c D$. The latter is transport closed, so the four-vector
calculation removes it. This includes count zero with zero connecting
map.

After all counts, the five-vector entry is a gauge cocycle in $A$
whose class is transport closed by the given equation at six. The
passive vanishing on $H^{26}(A)$ removes this last entry. All
filtrations are finite at the specified weight. Augmenting gives
the asserted primitive in $K$ through five.

## Replay

Use Python 3.11 or newer with python-flint. The first calculation
uses the preceding passive tables. The last two recompute the active
ranks separately.

~~~sh
python3 -IB support.py | cmp - support.log
python3 -IB forms.py --prime 1009 | cmp - forms.log
python3 -IB forms.py --prime 1013 | cmp - forms.log
~~~
