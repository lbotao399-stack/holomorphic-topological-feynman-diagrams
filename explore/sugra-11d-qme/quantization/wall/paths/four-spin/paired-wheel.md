# A paired lift of the order-one Hessian correction

Use $T$ for the first wall derivative, $Z$ for the ninth
two-spinor coefficient and $W$ for the
[signed Hessian](second-spin.md#the-signed-correction).
In $(TZ)^{[4]}$ let $D$ be the part cutting **both spinor
flags** of $Z$. It uses a hexagon with four other spinor sites
and one skew or transport site. Let $G$ on ordinary pairings
include all the four-to-two Hessian placements with scalar spin
trace of dimension $128$. Write $G_{\rm pair}$ for the
[ordered contraction](jacobi.md#an-arbitrary-four-spinor-input)
using the full Dirac trace, with the same Hessian multiplicity.
For a lift $\widehat D$ constructed below one has
$$
          G_{\rm pair}(\widehat D)=G(D)+W
                            \pmod{m-l\ge7}                       \tag{1}
$$
through seven vectors, where $2m$ is exterior degree and $l$
relative spinor order. This identifies the correction on one
specific four-spinor coefficient.

## A probe with the spectators held fixed

At the two spinor flags of $Z$ through seven, either a single
skew matrix $M$ acts on the pair, or there is the spin metric
with at most one relative derivative. In the first case $M$ is
the value of an exterior triple or quintuple. In the second,
$r\wedge r'=(r+r')\wedge r'$ on the paired momenta.
Transfer all derivatives of the whole pair onto its coefficient.
First allow an arbitrary test coefficient with the indicated
tensor type and an independent $M$ in the first case. Keep
these coefficients fixed in all field derivatives. Call this
two-spinor insertion $Z_*$.

The [heat identity](../../heat.md#the-two-identities) applies
to an arbitrary local insertion with a test coefficient.
In the ordered heat proof the coefficient is another external
wave at the insertion and supplies its own momentum. It has
no internal flag. The test is made before imposing any
constant-gauge or constant-translation invariance on $Z_*$.
For variable orthogonal dimension the first case uses an
arbitrary skew test label, so the calculation is a tensor
identity also on varying that label. Keep the infinitesimal
parameter giving the insertion its original parity.

Repeat the [second derivative calculation](second-spin.md)
with this input. Retain the term $T_2^{[2]}\delta Z_*$.
The only four-spinor first contact is $D_*$: the tree would
need a vector flag of $Z_*$ and the loop has only two available
flags. The order-zero Jacobi Hessian still vanishes by the
[parallel return estimate](six-contact.md#the-order-zero-jacobi-hessian-on-two-spinors).
The order-one Hessian is precisely $W_*$, since both spinor
flags at the second mark are required.

All terms other than $G(D_*)$ and $W_*$ agree on comparing the
scalar calculation with the actual differentiated identity:

* The first pure loop has at most six skew actions. The first
  two-spinor contact and the outer two-spinor contact on zero
  and two input spinors use only skew loops or open spin products.
* A theta in $T_2^{[2]} Z_*$ has at most seven actions on a
  closed spin cycle by the [parallel bound](four-arms.md).
  Its pure component has the same bound, or one may discard
  the bracket of any odd pure component by its relative order
  zero and exterior degree fourteen.
* The variation $\delta Z_*$ has no four-spinor term. In the
  skew case the gauge variation on the two flags gives the
  single action of $[A,M]$ up to the fixed sign. The transport
  of an undifferentiated pair can be moved off the whole pair.
  In the metric case the common gauge action cancels and only
  a differentiated gauge action remains, with no relative
  spinor derivative. Transport of the first-order metric
  expression gives the common transport of that expression
  and the Jacobian on its derivative index. The common transport
  can again be moved to the coefficient. Thus the same theta
  bound applies to $T_2^{[2]}\delta Z_*$, including a possible
  skew cut on the commutator.

The actual lower defects vanish. Subtracting the two identities
therefore gives
$$
         G_{\rm actual}(D_*)=\operatorname{ev}(G(D_*)+W_*)
                             \pmod{m-l\ge7}.
$$
On the right the positive sign follows from the left-coefficient
definition of $W$.

## Lifting before returning the spectators

Extend $D_*$ by simultaneous reflection on four negative spinors
and by zero on mixed chiralities. Take a paired lift by the
orthogonal invariant theorem on **only** the independent $M$
when present, the single additional skew site when present,
and the two groups of exterior ends. Include pair exchange and
the transposition on the two flags of each pair. The ordered
full Dirac contraction evaluates to $G_{\rm actual}(D_*)$.
There are at most $1+1+5=7$ independent skew labels in its
output. There are also at most $1+4+2=7$ in $W_*$, including
both additional sites of the lower defect. Therefore every
exterior half-degree satisfies $m\le7$, and the
[first possible relation](../spin-kernel.md#resolving-the-covariants)
at $17-m$ exceeds the number of labels. Equality of actual
evaluations in the quotient proves formal equality there.

Now restore the spectator fields in the arbitrary test
coefficient, using the original permutations, derivatives and
signs. The only differentiated slots of $Z_*$ in $D_*$ and
$W_*$ are the two spinor flags, so substitution gives precisely
$D$ and $W$ in (1). Momentum conservation at the mark transfers
the sum of all the restored spectator momenta. It cannot increase
the relative derivative order on the final pair. This proves
(1) without an independence assumption on the complete
coefficient of $Z$.

## Crossed pairings of an arbitrary coefficient

There is a separate useful choice of paired lift on a crossing,
even with many old matrix labels. Regard even Clifford matrices
as operators with the invariant transpose. Use the trace form
$\operatorname{Tr}_{\rm Dirac}(UV)=256[UV]_0$, where $[\ ]_0$
is Clifford scalar at the formal specialization. For each even
exterior degree take the corresponding identity tensor of the
trace pairing. In an orthonormal frame this is the sum of the
ordered Clifford basis words $\Gamma_I$ tensored with their trace
duals $\Gamma^I$, indexed by the strictly increasing support $I$.
The inverse tensor is equivalently the antisymmetrized metric
pairing on the two exterior groups with the same trace sign and
coefficient.

Orient a crossed path so contracting the first pair by an even
kernel $U$ should give $N U M$ on the second pair. Include any
ordinary transpose and its sign in this orientation. Use the
paired tensor
$$
       \sum_{\substack{I\\\text{even exterior words}}}
                       \Gamma_I\otimes N\Gamma^I M .             \tag{2}
$$
Degree by degree this equality is defined by the preceding
inverse tensor, with the usual factorial when both groups use
unrestricted alternating indices. Its trace against $U$ gives
$N U M$ by contraction on each exterior degree. Testing against
a second even kernel gives $\operatorname{Tr}_{\rm Dirac}(V N U M)$;
cyclicity yields the transposed paired tensor for the exchanged
orientation. These formal identities can also be checked before
specialization in sufficiently large orthogonal dimension using
the scalar trace normalized to 256, with exterior degrees fixed.

On actual sixteen-dimensional Clifford matrices the even
algebra is the sum of the two half-spin endomorphism algebras.
Its trace form is their orthogonal direct sum. The tensor (2)
thus has the required value on all-positive arguments and its
reflection on all-negative arguments, and vanishes on mixed
chiralities. In particular an extra factor of one half on this
crossing would give the wrong open product.

The formal sum in (2) is taken in increasing exterior degree.
For fixed input orders only finitely many terms enter the
[paired quotient](nine-high.md#a-finite-quotient-before-the-paired-contact)
or any given contraction: the output degree of $N\Gamma^I M$
is at least $|I|$ minus the sum of the word lengths of $N,M$.
A scalar trace against at most five actions already cuts the
first degree at ten. Evaluation in dimension sixteen cuts it at
sixteen. Thus the formula needs no inverse trace form on a
finite-rank quotient. It proves agreement for a crossing with
arbitrary old labels; it does not assert that two alternate
pairings of a full four-spinor cochain are formally equal.
