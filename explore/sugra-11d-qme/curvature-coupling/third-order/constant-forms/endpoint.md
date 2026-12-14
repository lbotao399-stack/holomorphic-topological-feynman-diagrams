# Why the Ward equations alone stop at the three intermediate counts

For the constant two-form equations, the three counts in the
[determination theorem](reverse.md) are sharp at ten inputs. At
generic conserving momenta one can have

* a solution with $C_1=0$ and $C_3\ne0$,
* twenty independent solutions with $C_9=0$, already independent
  on $C_7$.

These are solutions of **all** the linear Ward equations at once.
They extend to special-linear invariant polynomial symbols, symmetric
on forms, alternating on vectors and vanishing on inserting a constant
form. This extension allows high derivative orders. The construction
does not impose the two-loop weight or the full nonlinear differential
$Q_g C=0$. Thus an endpoint theorem for the physical cochains remains
possible with additional input.

## Operators

Fix $g\ne0$. Number slots from zero and use the volume of $V$ to
read a top exterior product as a scalar in square brackets. At momentum
$p$ a vector test $u$ belongs to $W=\ker p$, and a form test is
$p\wedge\alpha$ with $\alpha$ read modulo $p$. Denote by $X(c)$ the
functional $u\mapsto c(u)$, and by $F(v)$ the functional
$\alpha\mapsto\alpha(v)$, with $v\in W$. Give the first functional
odd parity and the second even parity. For a constant two-form $f$
define an odd operator on these coefficients by
$$
 D_f X(c)=g F(k),\qquad
 \alpha(k)=[c\wedge f\wedge p\wedge\alpha],\qquad
 D_f F(v)=X(f(v,-)).
$$
On a tensor product sum its actions on single slots with the sign
$(-1)$ to the number of preceding odd slots. Then $D_f C=0$ is exactly
the [Ward identity](ward.md#1-equations-on-the-seven-input-symbol).
Indeed the first term on replacing a form evaluates $c$ on
$g(f\wedge p\wedge\alpha)^\sharp$ and the second is
$-(\iota_u f)(v)$ on replacing a vector. Placing a new odd argument
first cancels the preceding-slot sign for the first term.

On a single slot the anticommutator is
$$
 D_fD_h+D_hD_f=g[p\wedge f\wedge h]\,1.
$$
For $X(c)$ use $p\wedge\iota_u(f\wedge h)
=-\iota_u(p\wedge f\wedge h)$ since $p(u)=0$. The identity on the
other block follows by transposition because both off-diagonal maps
are skew on the dual spaces. Actions at distinct sites anticommute.
Consequently **all ten operators anticommute and each squares to
zero** when $\sum_i p_i=0$.

This also gives a sharp count of solutions to the Ward equations
alone before permutations. More generally take $n\ge4$ nonzero balanced
momenta spanning at least three dimensions. The ten generators are
independent in the direct sum of the $n$ local two-form spaces $\Lambda^2 W_i^*$. A two-form restricting
to zero on each $W_i$ is divisible by each $p_i$ and vanishes.
The direct sum carries the nondegenerate symmetric pairing given
above, since the wedge pairing in four dimensions is perfect. Choose
ten dual generators with pairings $\delta_{ij}$ against the original
ten. Each original generator cuts the common kernel of the preceding
ones exactly in half. Its image on that space equals its kernel,
since applying its dual to a killed element gives a preimage and
preserves all preceding kernels. At each step an unused generator
plus a suitable multiple of its dual is an invertible odd map on
the current kernel, provided an unused pair remains. At the last
step the orthogonal complement of the twenty generators is nondegenerate
of dimension $6n-20>0$ and contains a vector of nonzero square, giving
the same parity equality. Thus from $8^n$ coefficients there remain
$2^{3n-10}$ solutions, with exactly $2^{3n-11}$ in each parity.
At ten slots this gives $2^{19}$ odd solutions.

## Losing the one-form sector

Take a covector basis $e^0,\ldots,e^4$, put
$A=\langle e^0,e^1,e^2\rangle$ and set
$$
 h_i=(p_i\wedge e^0\wedge e^1\wedge e^2)^\sharp .
$$
The seed $\bigotimes_i F(h_i)$ is killed by $D_f$ for
$f\in\Lambda^2 A$. Apply the other seven basis operators, in
lexicographic product order, to that seed. Anticommutation and
square zero kill the result under every $D_f$. It has odd parity.
The seven changes from an initial ten forms leave at least three
forms in every term.

On testing the first seven positions by vectors and the last three
by forms, all seven changes must hit different positions. The sign
for the rightmost factor acting first is the sign of the assignment
permutation. The value is
$$
 \det\bigl(f_j(h_i,u_i)\bigr)_{0\le i,j<7}
 \prod_{i=7}^9\alpha_i(h_i).
$$
The [integer fixture](endpoint.json) gives
$2944111428982339920\,(-86)(-3)(25)
=18989518716936092484000$.

## Losing the nine-form sector

Fix $\tau=e^4$. Choose ten vectors $h_i\in\ker p_i\cap\ker\tau$
with sum zero. Use the seed
$$
 \sum_{i=0}^9 (-1)^i
 X(\tau)^{\otimes i}\otimes F(h_i)\otimes
 X(\tau)^{\otimes(9-i)} .
$$
Each $D_{\tau\wedge a}$ kills it. The action on $X(\tau)$ is zero,
and the action at the form slot gives $-a(h_i)X(\tau)$, with the
preceding-slot sign cancelling the seed sign. Apply the six remaining
operators, those for $f=e^a\wedge e^b$ with $0\le a<b<4$. This time
there can be at most seven form arguments, and again every $D_f$ kills
the result.

For each of the six generators write $k_{ij}$ for the vector from the
first operator formula with $c=\tau$, momentum $p_i$ and $f=f_j$.
If the set of form positions is $I$ of size seven, the value is
$$
 (-1)^{\sum_{i\in I}i}g^6
 \prod_{i\notin I}\tau(u_i)\,
 \det\bigl[\alpha_i(h_i),\alpha_i(k_{i1}),\ldots,
                  \alpha_i(k_{i6})\bigr]_{i\in I}.
$$
Order the rows by increasing slot. For seed position $i$ of rank
$q$ starting at zero in $I$, six sites turn from odd to even.
The signs from the seed and preceding slots contribute
$\sum I-(6-q)$ in the exponent, plus the inversion number of the
assignment to the six operators. This gives the indicated determinant.

The vector choices for $h$ have dimension $10\cdot3-4=26$ generically.
Indeed the distinct hyperplanes in $\ker\tau$ span that four-space.
The six columns $k_{\bullet j}$ lie in the same space by conservation,
are independent when the $p_i$ span, and give zero determinants.
With $\tau(u_i)=1$ on vector tests, forty evaluations give rank 20
over the rationals on a basis of the 26 choices. A minor of size 20
has residue 49639 modulo 1000003. Thus the dimension visible at
seven forms in this family is exactly twenty. The exhibited bases
use pair differences, with entries
$\pm(p_i\wedge p_j\wedge \tau\wedge e^a)^\sharp$ at $i,j$.
They therefore vary algebraically with the momenta.

## From a single frame to polynomial symbols

The fixture has all 252 absolute five-momentum minors distinct and
nonzero. Replace the constant covector frame in the construction
by the linear combinations of $p_0,\ldots,p_4$ with fixed rational
coefficients which recover that frame at the fixture. The construction
uses the volume and these covectors only, so it respects special-linear
changes of coordinates. In the nine-form example use the indicated
pair differences. All operator identities are pointwise in momentum.
To express the functional $F(v)$ directly on a closed field strength,
evaluate it on $(t_i,v)$ with $p_i(t_i)=1$. One can take for $t_i$
the corresponding dual vector of a five-momentum frame containing
$p_i$. Clear these denominators with a common product of minors.
All denominators are nonzero at the fixture. Further multiply by
the square of the product of all five-momentum minors. This supplies
at least two powers of momentum at each slot, even when the primitive
test letters are the field strengths themselves.

Finally let $d(p)$ list the 252 signed five-momentum minors in fixed
order. At the fixture the vectors $d(\pi p)$ for permutations $\pi$
are pairwise nonproportional. Proportionality would give equality
of absolute entries by the maximum absolute entry, so the relative
permutation fixes every five-subset and is the identity. For each
nonidentity permutation multiply the symbol by a homogeneous linear
function of $d$ vanishing on its permuted fixture but nonzero on the
original. Such functions exist over the rationals. Sum over slot
permutations with the odd-letter signs. At the original fixture only
one summand survives, with a nonzero common scalar multiplier. This
preserves the stated nonvanishing and independence. The result is a
finite polynomial local symbol with the required permutations and
constant insertion zeros. Its Ward equations hold modulo total
derivatives by conservation. The same extension by zero to degenerate
momenta follows directly from the extra product of minors.

## Replay

Run in this directory with Python and python-flint. The script also
checks all $10\cdot10^2$ single-site anticommutators at the fixture,
clearing coordinate denominators and taking $g=1$.

~~~sh
python3 -B endpoint.py | cmp - endpoint.json
~~~

An [independent calculation](../../../../../notes/reviews/2026-12-13-planar-nine.md#separate-endpoint-check)
checks the signs over all six-operator permutations and gives rank
twenty on new tests without first choosing the 26 seed vectors.
