# The third contact with two fourth traces

Use the [common choice](matching.md), the [single-mark removal](one-mark-descent.md)
and the [two-mark primitive](two-mark.md). Let $P$ be the ninth pure
coefficient, $Z'$ its two-spinor coefficient with the spin metric
completion removed and $C'$ its four-spinor coefficient with both
metric completions removed. We use $T,T_2,T_3$ for the three wall
derivatives and $\pi_{11}$ for eleven cyclic Lie-degree-two factors.
In this projection through seven vectors the direct $T_3^{[0]}$
vanishes on the following inputs, including their spin metric partners.

* All of $P$.
* $Z'$ with a fourth trace at five or seven vectors.
* All of $C'(4)$, and every four-spinor term with an intact fourth trace.

Also $\pi_{11}T_2^{[0]}U=0$ for the tenth pair $U$ in the
[two-mark calculation](two-mark.md), including its mixed triple
and quintuple case and the terms with fewer old metric currents in the
[same construction at seven](seven-rest.md#one-old-fourth-trace).
These are statements about cochains.

## A short trace test

On $h$ vectors at the twelfth wall equation there are $q=29-h$
external skew letters. Suppose $h\ge4$. An intact symmetric skew
triple or quintuple, also with arbitrary jet derivatives on the
whole matrix, kills the projection. Indeed keep the matrix as a
single skew label while evaluating the remaining scalar spin traces,
adjoint commutators and ordinary metric contractions. This leaves
at most $25-2=23$ labels. Each nonempty trace needs at least two.
In eleven traces the indicated label $M$ therefore lies in a trace
of length two or three. On polarized matrix entries
$$
        \operatorname{tr}(MXY)=\tfrac12\operatorname{tr}(M[X,Y])
$$
by skew transposition. Consequently the trace is a pairing of $M$
with a Lie word. Cyclicity gives the symmetric fourth or sixth trace,
killed by the projection. Polarize the ghost coefficients first,
keeping their ordered sign. A conjugation or a string of commutators
on $M$ can equivalently be transferred to its partner.

## The direct contact

The [vector cutoffs](../../twelve.md#vector-counts-and-internal-spinors)
leave pure inputs at six or eight vectors. At six there are at least
two fourth traces. At eight there is at least one. Write $s,r$ for
the counts of metric currents and fourth traces. Thus $s+r\le6$.
The four-spinor terms entering the pure equation occur only on the
[open three-loop core](third-contact.md#topology) with all four marked
flags spinorial. Every old fourth trace is intact. At four the only
remaining terms are $B_3 B_3,B_3 B_5$ with $B_j=[Q,F,\ldots,F]_{j+1}$,
$F=\partial A$, $Q=[\Psi,\Psi]/2$. Differentiating either whole
bilinear leaves the skew matrix in its slot intact. Apply the short
trace test also for crossed pairings.

In the three-loop graph a pure mark has six vectors and internal
valence at most four. Any fourth trace hit only once gives an intact
triple. To escape the test requires four skew flags on two fourth
traces. Deleting the mark leaves a connected tree so there is no
internal spin cycle. The ordinary tree gives one cyclic trace on its
skew flags, by successively evaluating Lie brackets or scalar
transports at its vertices. Contracting the first flag into the
marked traces joins two traces, and each of the other three can
add at most one. Thus at most $s+r+3\le9$ cycles occur. On the
spin metric completion two spinor flags already use half the
valence, leaving a fourth trace or triple. For a single $B_j$
with at least one old fourth trace, after the two spinor flags
there are at most two skew cuts. Two on the same fourth trace
leave $B_j$ intact. Any other placement leaves a fourth trace
or triple.

At two loops the only mixed possibility has one bulk form cubic.
The open graph on all $a$ wall vertices then has $o=a-1$ edges.
Indeed $c=b+2$ closed edges on $b$ bulk vertices and
$c+o=b+a+1$. Its cycle number is at most one by the separate
dilations if all cycles are open. In a forest each branch entering
the mark gives a Lie word. The same holds for branches off the
unique open cycle. In particular a spinor mark on that cycle
retains its fourth trace. For a pure mark away from the cycle,
at most one branch can lead to the cycle. Every fourth trace
either stays intact in cyclic Lie degree or gives a symmetric
triple in the one exceptional slot. The other three entries of
that triple are Lie words. The short trace test applies since the
output has at least five vectors. A pure mark on the open cycle
forces that cycle to be skew. It can add at most one trace by
the two index lines of the adjoint string. There are two open
components, so the other tree adds at most one. This gives
$s+r+2\le8$.

In a one-loop mixed graph the open subgraph is a forest.
An all-open loop can have the second-order wall vertex. The
mark is bivalent, has at least six vectors on pure input and
cannot lose a vector. Thus the two cuts leave a fourth trace
or a triple. Spinor cuts retain a fourth trace as well. A bulk
tree differentiates only a vector at the mark. In an open tree
there is a single skew cut, and a pure input at eight cannot
reach seven. This proves the direct assertion.

## The tenth primitive

Regard the old metric arguments as independent when forming
$U=\mathcal W'_{\mathscr R}(J')$ as in the
[tangent calculation](two-mark.md#the-primitive), then specialize
them and retain the spin metric correction. Here $J A=-Y$ and
$Y=Y_0+Y_1$ is the gradient in $Q$, through degree one in $Q$.
The primitive has at least four vectors, at least five in its
pure part.

The pure coefficient has at most seven cycles. A bulk tree at
order two adds at most three since the bulk input has at most
four potential slots and one is used at the mark. In an open tree
the seven-letter wall vertex has a gradient given by Lie words
with at most two metric spectators. The one-loop mixed forest has
at most one other open component. A skew theta adds at most two.
A spin theta cuts a single cycle twice or cuts different cycles.
On the [two spin arms](../theta-contact.md#the-two-spinor-arms)
there are at most three cycles before joining the two endpoint
labels. Joining through a double cut can split at most one more
cycle, leaving at most $7-1+3+1=10$. The two different cuts
cannot split a cycle. These estimates hold on arbitrary words
in the original traces.

On two spinors only a theta is possible. Its mark has at most
one skew cut besides the spinor pair. Any surviving fourth trace
from the construction of $U$ is therefore either intact or hit
just once. The same test applies to the metric completion of a
pure primitive containing a fourth trace. The other pure primitive
has at most five cycles, hence its spin metric replacement leaves
at most four. The scalar spin pair and at most eight ordinary
bivalent sites, even with one more cut on a remaining cycle, cannot
supply the missing seven cycles.

Without a surviving fourth trace, the mixed block on $Y_1$
and the skew block on $Y_0$ each have two intact odd matrices
from the marked bilinears or the cut fourth trace. The theta
can cut at most one, so the short trace test applies.

The last case is the skew derivative on $Y_1$ with $Q$ left whole.
It is one skew matrix on the spinor pair and has at most six
cycles, by the [single-chain and double-cut counts](two-mark.md#two-spinor-term-of-the-primitive).
Transfer all derivatives off the whole $Q$. For a bivalent theta
mark there are at most seven ordinary sites besides the mark.
After joining the two ordinary endpoints through the skew arm
this gives at most $6+\lfloor(1+7)/2\rfloor=10$ cycles. A cut
on a spectator cycle gives at most
$5+\lfloor(1+1+8)/2\rfloor=10$, since the remaining segment at
the skew flag is a single skew label. A cut on the spinor matrix
itself leaves the two end labels joined through a differentiated
matrix word. On its two index lines this can split at most one
of the three cycles allowed by the parallel spin arms. The total
is at most $6+3+1=10$.

For the sign, if $J_{10}$ is the unshifted tenth pair and $K_{11}$
the eleventh insertion, the pure twelfth source is identically
$$
 T^{[0]}K_{11}+T_2^{[0]}(J_{10}+U)
               +T_3^{[0]}H_9-T_2^{[0]}U .
$$
The corresponding eleventh source is
$T^{[0]}(J_{10}+U)+T_2^{[0]}H_9-T^{[0]}U$.
This substitution leaves the eleventh insertion itself fixed.
The argument does not supply the eleventh two-spinor equation.

Run `python3 -IB two-fourths.py | cmp - two-fourths.log` for the
finite cut counts.
