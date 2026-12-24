# Small-label spinor errors after the paired contact

Use the [two-spinor evaluation kernel](../spin-kernel.md) $K_S$
modulo $m-l\ge7$, where $2m$ is exterior degree and $l$ the
relative spinor order. On this page $q$ counts **all** skew
matrix labels, including $r\le2$ distinguished independent skew
matrices. The other $q-r$ are positive gauge jets. The
distinguished matrices may be the jets of adjoint test fields
with the usual point gauge action, or fixed covariant labels
with zero positive gauge differential. Allow arbitrary colourless
test coefficients. Let $d_g^S$ be the gauge differential with
abelian spinors.

Then
$$
        H^{q-r}(K_S,d_g^S)=0\qquad (q\le10).
$$
At $q\le9$ a gauge cocycle in this kernel is already zero as
a cochain. At $q=10$ every kernel primitive at nine labels
has zero scalar contact with five further skew actions.
The assertion applies before substituting the distinguished
matrices by composite words. It requires closure on those
independent arguments.

## Gauge support

Use the [relative momentum](../spin-ten/comparison.md#a-lift-on-all-gauge-orders)
and eliminate the sum of the two spinor momenta when integrating.
The differential on an adjoint test field and its derivatives
only uses positive gauge jets after cancellation of the common
rotation. Filter by derivative order on the distinguished test
fields. Their associated action is zero, so retain them as
independent skew labels. The resolution remains valid on this
multilinear summand: first take two ordinary endpoint variables
for each distinguished label and then alternate those two.
One does not alternate a distinguished test field with an
ordinary gauge letter. All lifting and projection steps are
equivariant on these extra tensor factors.

Use the [generator filtration](../spin-ten/comparison.md#the-generator-filtration).
There is only the first family and the free quotient of half-degrees
$m>8$. After positive splitting each path containing no
distinguished label is an ordinary exterior first-jet word.
A distinguished label can interrupt this calculation only on
the path carrying that label. Indeed the gauge splitting acts on
the other paths by the tensor product differential, as in the
[open calculation](../README.md#the-open-paths). The same
statement in a word with distinguished letters follows by
cutting at each such letter and splitting the intervening
ordinary runs. Filtering by $m$ in the free quotient, at least
$m-r$ paths are ordinary odd words. At most five of those are
singletons. Thus at least $3(m-r)-10\ge11$ ordinary gauge
letters would be needed at $m\ge9$.

For the first family in resolution index $t$ there are
$17-m+t$ open paths. The excess over one label per path, plus
all cycle lengths, is $q-17+m\le1$. Only $m=7,8$ occur at the
middle position. Neither a cycle nor an ordinary odd word of
length at least three is possible. In the transposed endpoint
shape $(17+t,17-2m,1^t)$ there are $17+t$ first-head ends.
An ordinary doubleton is skew on its endpoints. Only the at
most five ordinary head-head singletons and at most $r$
paths with a distinguished label can have two first heads.
It follows that
$$
            17+t\le 17-m+t+5+r .
$$
This leaves only $m=7,q=10,r=2$. Every path is then a
singleton. Moreover the retained sign gives $l\ge2$.

## Positive symbol order

Take the constant insertion before joining on the page after
splitting. Both have the same shift of $t+l$, and insertion
alone preserves $t$. At fixed $t$ and $f=m-l$ the symbol
calculation at the remaining position has only singletons.
Use the [dual test on the three raisings](../spin-kernel.md#positive-symbol-orders)
with the two distinguished singleton factors adjoined. In
the order $1,\tau,2$ the weights at relative order $l$ are
$(17+t,t+1,16-2m)$. The insertion test on the dual removes
a fresh ordinary $22$ singleton and multiplies by the
corresponding spin momentum. The distinguished tensors are
unchanged. This is the same Pieri test: it extracts two labels
from the new skew factor only, never from a distinguished
factor. The proof by the two successive raising filtrations
applies to the full tensor product since all three operators
are the diagonal matrix units. In particular the positive
linked-weight contractions and the first-degree surjectivity
of the even raising hold at the same shifted weights.

For clarity, on taking this last insertion test first one
keeps $l=0$ with no **ordinary** $22$ singleton. The two
distinguished factors are still the full tensor factors.
The opposite raising on the $1,\tau$ pair preserves this
restriction. For the $\tau,2$ pair the ordinary $12$ and
$1\tau$ singletons cancel, leaving the ordinary $11$ and
$2\tau$ singletons. Every distinguished factor also has the
opposite action, so its surviving two ends must both be
first heads. In degree $j=l\ge2$ the only remaining possible
cohomology is on this latter raising, at weight
$$
                   (17+t,\ t+1+j,\ 16-2m+j).
$$
There are at most $2(5+2)=14$ first heads. Thus the test is
exact and the actual insertion page has zero at the sole
candidate. This proves the assertion by the finite filtrations.

At eight or fewer labels there is no kernel at any degree:
the [first relation](../spin-kernel.md#resolving-the-covariants)
needs $17-m$ labels, while an exterior half-degree $m$ needs
at least $m$. Thus the conclusion at nine is literal vanishing
of a closed cochain. At nine the only possible kernel terms,
closed or otherwise, have $m\ge8$. They cannot close against
five further actions.

In particular the same exactness holds at a fixed total of
matrix and vector arguments, if the vector terms use the usual
transport differential and $q\le10$ throughout. Remove each
successive vector term by a gauge primitive. The induced
transport term has one fewer matrix label and so still lies
in the stated range. This step assumes that the chosen test
fields form the indicated coefficient complex, including their
specified gauge actions.
