# A primitive with a bound on the number of paths and cycles

Use the ordered two-spinor [coefficient complex](../clifford.md),
then impose negative formal transpose. Write $h,q$ for the vector
and skew counts, $n=h+q+2$ for total cochain degree, $a$ for the
number of closed traces, $2m$ for Clifford exterior degree and $l$
for relative spinor momentum order. Thus a formal matching has
$m$ open paths. Put
$$
        R=2a+m,\qquad L=R+l,\qquad f=m-l.
$$
Let $B$ be the hexagon taking two spinors to pure output, including
its vector sites. The projection $\pi_{11}$ keeps eleven cyclic
Lie-degree-two factors. Use the abelian spinor differential $d_S$.

At degree twenty-seven suppose $S$ satisfies
$$
                       d_S S=0
$$
modulo $L<17$, intact traces or matrices as specified below, and
optionally $f\ge7$. Suppose every term left satisfies
$$
        R\le16,\qquad
        m\le5\quad\text{or}\quad(m=6,\ R\le14).                 \tag{1}
$$
There is a degree-twenty-six primitive $V$ with
$$
               S=d_S V\quad\text{in this quotient},\qquad
               R(V)\le15,\qquad \pi_{11} B V=0.                  \tag{2}
$$
Without the $f$ cutoff only $R\le16$ is needed. The calculation
works also through any fixed vector cutoff. The contact in (2)
vanishes as a cochain. It requires no vanishing of a transport
cohomology group at vector degree three.

## Which terms can be suppressed

Allow an intact closed trace of cyclic Lie degree at least four.
Also allow $t\ge1$ disjoint intact skew matrices, each a completely
symmetric product of an odd number at least three of skew Lie words,
at any positions inside the open paths or closed cycles, if
$$
                            h+2t\ge6.                            \tag{3}
$$
Take the linear span, with the symmetry imposed on the entire
matrix in each slot. These terms form a subcomplex. A gauge
splitting substitutes a Lie word in one of the entries. A vector
variation or total derivative differentiates an entry by the
product rule. Spinor differentiation inserts a new skew matrix at
the exterior ends, possibly joining paths or closing one. The old
matrix blocks remain intact even if reversed, by skew transpose.
A closed cycle remains closed and higher cyclic Lie degree is
preserved. The argument works on the span before any choice of
complement. Transposition and elimination of one spinor momentum
preserve it.

On degree twenty-six a contact followed by the projection kills
these terms by the [short trace test](two-fourths.md#a-short-trace-test).
Indeed with $v\ge0$ extra vectors the number of labels after
compression is at most $29-h-v-2t\le23$. In eleven nonempty
cycles each indicated matrix is in a trace of length at most
three and pairs with a Lie word. The other exclusions are killed
by $2\#\mathrm{cycles}\le R+5-v$ and $m\le5-v$ for a
nonzero scalar trace. These exclusions are differential and
transpose stable by [the two filtrations](../spin-reduction.md#the-two-filtrations).

## Keeping the primitive below the contact threshold

A fixed inequality on $R$ alone is not a differential quotient.
Instead filter by increasing
$$
                         n-2-R=h+q-2a-m .
$$
This quantity never decreases. An ordinary gauge splitting or
vector variation leaves $a,m$ fixed. A positive gauge action on
the spinor can add a path, preserve $m$, or remove one path.
Only in the last case can it create a cycle, and then at most
one. Hence $R$ increases by at most one. At fixed $n-2-R$ take
the highest $L$ first, then highest $m+l$. The leading map
preserves all three values. It must add one open path by using
both new Clifford ends, since closing one path lowers $m+l$.
It must transfer exactly one spinor derivative to a new skew jet.

In the five first-jet directions the leading operator is therefore
a common nonzero multiple of $\sum_i x_i\partial_{\zeta_i}$,
where $x_i$ inserts the odd singleton path of that first jet and
$\zeta_i$ is the corresponding relative momentum variable.
The summation is the evaluation on the five directions. This
uses the [first-jet Clifford action](../spin-reduction.md#removing-the-spinor-derivatives)
on the **cochains**. No gauge splitting cohomology is taken.
Indeed before finite-dimensional evaluation the formal matching
space at fixed $m$ consists of paths with exterior ends and closed
cycles. Interchanging whole paths permutes two pairs of ends with
an even sign. Thus the singleton paths of exactly one first jet
form a free exterior factor, with all longer paths, higher jets
and cycles as spectators. The reverse operation removes one
such singleton and multiplies by the corresponding momentum,
with the reciprocal common coefficient. It preserves the
excluded spans of traces and matrices: a one-letter singleton
cannot be inside a marked block. This also proves that counting
these singleton factors respects those spans.

The anticommutator is multiplication by $x+l$ for $x$ singleton
factors of that kind. At $n=27$, the first inequality of (1)
means $n-2-R\ge9$. Since $L\ge17$, every term has $l>0$.
Divide the reverse operation by $x+l$. Applied to the leading
cycle it gives a primitive with $R$ lower by one, $m$ lower by
one and $l$ higher by one. The full differential of this
primitive has both $R$ and $m$ at most their original bounds.
In particular if a new term has $m=6$, it arose from one with
$m=6$ as well and still has $R\le14$ in (1).

For the cutoff version, the leading wedge on an input in (1)
cannot be lost to $f\ge7$: for $m\le5$ its new $m$ is at most
six, and at $m=6$ one has $l\ge3$. The reverse operation
decreases $f$ by two. Thus the leading cycle in the quotient
is a cycle for the same Koszul calculation before imposing the
cutoff. This assertion does not require a contraction of the
entire truncated complex. The leading transpose sign depends
only on $m-l$ modulo two, and is preserved by the reverse map.
Project a lift of the primitive to negative transpose at each
step. The lower-order transpose terms preserve $a,m$ and lower
$L$.

Subtract the full differential and continue in the three finite
filtrations. All terms of the primitive have $n=26$ and
$n-2-R\ge9$, hence $R\le15$. The reverse replacement preserves
derivative number, all other spatial weights and the number of
vectors. This proves (2). In particular the proof does not
multiply cochains by an inverse differential operator.

## Keeping a source in the equation

For instance let $K_0,K_2$ denote the pure and two-spinor
eleventh coefficients and suppose the formal equation is
$$
                d_S K_2+\beta K_0+A+S=0 .
$$
Here $\beta$ substitutes the spinor bracket in a skew input,
and $A$ comprises the other source terms. The required test
for (2) on the proposed low part $S$ is
$$
                      \beta dK_0-d_S A=0
$$
in the indicated quotient, by $d_S\beta+\beta d=0$ and
$d_S^2=0$. Under this hypothesis remove $S$ by $K_2\mapsto K_2+V$
in that quotient. The correction in the pure twelfth contact is
$-\pi_{11}B V=0$. If the test is unresolved one must retain the
source. Vanishing of $\pi_{11} B S$ alone does not imply it.

For the [crossed block](two-fourths-spin.md#a-bound-on-the-crossed-block-itself)
the estimate (1) applies. Before the reconnecting skew cut there
are at most six independent labels beyond the old currents.
To have $m=6$ requires all six on separate paths and no new cycle.
Reconnecting two labels on separate paths cannot split a cycle
or create one. Thus $R\le2\cdot4+6=14$ in this case.
If one odd label remains with $h\ge4$, or both remain with
$h\ge2$, use (3) instead. The other terms in the differential
of this block must be accounted for by the preceding source test.

Run `python3 -IB spin-deficit.py | cmp - spin-deficit.log` for
the filtered arrows, the cutoff and the five-direction contraction.
