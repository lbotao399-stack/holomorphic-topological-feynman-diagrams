# Differentiating the old vector slots

Use $X$ for the odd divergence-free vector ghost. In the
[derivative equations](../../twelve.md#the-actual-identity-and-simultaneous-changes)
the mark may already depend on $X$. One can use independent
coefficient jets and still differentiate precisely those vector
slots. In particular the value of a first variation has a second
variation. We give the construction also for a primitive which
will itself be used in one more contact.

## The flag bound

Let $\ell$ be the loop number of a connected heat graph with a
distinguished **wall** vertex. Deleting the distinguished vertex
leaves a connected graph. Indeed, ground it in the
[complex current equations](../../heat.md#bounds-for-ordered-heat-times-on-the-half-space).
For each component of the deletion, take all its remaining edges
and all its edges to the distinguished vertex. Currents on these
edges depend only on that component's times and are unchanged by
their common dilation. This holds also for a component consisting
of one other vertex. The real block separates by these same
components because the distinguished wall position has zero
normal coordinate. After taking the bulk position differentials,
simultaneous dilation of the closed times in one such component
is horizontal in that block, as follows by rescaling the bulk
positions there. The positive half-lines are unchanged. Thus two
components would give two independent dilation kernels on the
lower face, impossible for its time degree $e-1$ on $e$ edges.
Self-edges vanish. For a mark of internal valence $k$ the cycle
number after deletion is therefore $\ell+1-k\ge0$.

Suppose an order-$p$ derivative consumes $u$ **old vector**
arguments at the mark, and the counts of spin pairs at input
and output are $j$ and $j'$. If $u>0$ there is a bulk vertex.
The all-order-zero case with a wall mark has no bulk vertices
at positive loop number by the [bulk-edge count](../../twelve.md#vector-counts-and-internal-spinors).
At tree order a vector cut in a positive-order derivative also
satisfies $\ell+1\le p$. Hence
$$
           u+2\max(j-j',0)\ \le\ k\ \le\ell+1\ \le p
                        \qquad(u>0).
$$
For $u=0$ use $j-j'\le p$. Indeed at least $2(j-j')$
spin flags must be cut, and $k\le p+1$ suffices for $p\ge1$.
A bracket substitution at order zero can only increase $j$.
Thus along any chain ending on the pure term at determinant
twelve, an input at determinant $n$ needs at most
$$
                         r\le12-n-j                                  \tag{1}
$$
old vector cuts, even when further explicit vectors are supplied
along the way. A gauge or coefficient homotopy which leaves the
old vector slots untouched has cost zero here.

At equality $r=12-n$ one has $j=0$. To feed another such
saturated row each derivative must spend its full order on old
vector cuts and supply no new marked vector. Thus all flags
at the mark are vector flags. Every old cyclic factor retains
its Lie degree. Gauge splitting also preserves these degrees
and the bracket substitution cannot reach another such row.
One can keep only pure metric projections at saturation
when the final output is a pure metric projection, provided
the intervening changes there preserve the cyclic projections.
At determinant nine the pure input contains a fourth trace
in every monomial, so the third variation is then absent.
At eleven the first variation of the **metric** part of $K_0$
must still be included. In particular the tree on $\pi_9 K_0$
is not excluded by this rule.

## Independent coefficients

Choose homogeneous generators $e_\lambda$ for the old nonvector
inputs over total translations, equivariantly for linear fields.
One uses the full point jet module, or the specified module of
free currents and whole marks, before substituting actual gauge
letters. The following facts justify using free generators.

* An unrestricted marked input has a free momentum. For an
  ordered spinor pair one can eliminate one spinor momentum,
  preserving the relative order filtration. Transpose and finite
  permutation projections split. One can also use the
  [projective translation splitting](triple.md#the-two-transport-images-before-projection)
  on the specified invariant subquotients.
* Pure products here have total syzygy degree greater than
  five, both on the full positive skew jets and on the products
  of closed $D,C_4$. The [translation estimate](../../current.md#integration-and-gradient-shifts)
  kills higher translation homology already before adjoining
  the vector slots. A homogeneous linear-equivariant lift of
  the quotient by translations generates by induction on
  degree and has no relations by vanishing of first homology.
  The same argument applies after the finite colour projections.

For a term at $h$ vectors, its integrated symbol thus has a unique
form $\int K^\lambda(X)e_\lambda$ for this choice of generators.
Every total translation on the nonvector inputs has been
transferred to the coefficient with its integration sign.
Old marked derivatives remain derivatives of the **whole**
factors specified by the mark. In particular one may choose
the total momentum on a whole bracket factor as the free
momentum. Operator formulae below sum over the independent
generator labels.

Introduce another odd divergence-free vector $V$, allowing its
value as well as positive jets, and put $Z=X+V$ in this section.
Here $Z$ denotes the vector being varied and is unrelated to a
two-spinor coefficient. Use
$$
 \begin{aligned}
 dX^i&=-X^j\partial_j X^i,\\
 dV^i&=-X^j\partial_j V^i-V^j\partial_j X^i-V^j\partial_j V^i ,
 \end{aligned}
 \qquad dZ^i=-Z^j\partial_j Z^i .                                  \tag{2}
$$
Replace the Taylor coefficients of $K^\lambda(X+V)$ by
independent fields
$$
          \sum_{r=0}^{h} K_r^\lambda[V,\ldots,V],\qquad i=h-r.
$$
The field $K_r^\lambda$ has assigned vector count $i$ and is
a local multilinear operator on $r$ labelled vector jets. Its
coefficient jets are unrestricted. The Taylor coefficient
includes the usual $1/r!$ when expressed by derivatives.
Order the coefficient before its arguments. The graded
symmetry on odd vector tests evaluates the alternating old
slots with their original signs. Only one independent coefficient
field occurs in any term. In taking the tests unrestricted in
order zero one avoids imposing a noninvariant restriction on
$V(0)$ in (2).

Use $Z$ as the vector ghost in every gauge, spinor and transport
operation on the point expressions. In a contact differentiate
**$Z$ at fixed $X$**, that is, differentiate $V$ and keep the
independent coefficient fields fixed. All holomorphic derivatives
are prolonged. Set $V=0$ only after the desired differentiations.
For example the tree with two metric currents uses the full jet
of the inserted divergence-free vector on one of these slots.
Before taking any outputs the ordinary differentiated heat
identities hold with these coefficients. Indeed the variables
$Z,X$ in (2) have separate differentials. A free coefficient
or an $X$ jet is a spectator for the operations on $Z$.
Its derivatives at a marked density obey the product rule,
as in the [local test](output-maps.md#passing-to-point-actions).
Any differential on the spectator fields independent of $Z$ and
the gauge letters commutes with these operations with the graded
sign. Unmarked vector arguments in a positive-order operation
are positive by the [relative heat test](../../heat.md#relative-tests-in-the-wall-operation).
This test on the unmarked vertices requires no positivity of
the old marked $V$ slots.

## The coefficient differential

Write the required equations as a list with the left hand side
the ordinary differential of an integrated insertion. In the
independent expression impose the **same** equations before
setting $V=0$, using (2). On each coefficient take the
coefficient of $e_\lambda$ after transferring translations and
then the prescribed Taylor degree in $V$. This determines
$dK_r^\lambda$ on the undifferentiated coefficient, and hence
on all jets by prolongation. In particular it is independent of
$V$ and of the actual gauge and spinor fields. This prescription
includes the action on derivatives of coefficients. To see
uniqueness, the tests $e_\lambda$ times the $V$ jets are free
over their joint translation. In a free translation factor one
can change its momentum to total momentum by subtracting the
sum of the other momenta, with all single-slot constraints
unchanged. The remaining tests have only the prescribed linear
relations and symmetries of the vector slots.

For an equation on the free marks this is equivalently adjoint
operator transport with the indicated source. In particular if
$\rho(Z)$ is the action on their coefficients obtained by
integrating the transportation of the tests, then
$$
   (d+\rho(X+V))\sum_r K_r[V,\ldots,V]
                    =\text{prescribed coefficient source}.          \tag{3}
$$
Here $d$ on the left includes (2) on the $V$ arguments.
For integrated operators with actual gauge inputs one also
transfers gauge splitting and bracket substitution from the
tests. These terms have their total signs determined by the
left product rule in the integrated equation. The parts of
(3) containing $\rho(V)$ and $-V^j\partial_j V^i$ use $K_{r-1}$
in the equation for $K_r$. Omitting them would change the tree
on a transport vector. In particular the rule differs from
declaring every Taylor coefficient separately transported.

Squaring an imposed equation leaves the integral of the squared
coefficient differential times the free tests, whenever the
ordinary consistency identity of its source holds. Thus the
coefficient differential squares to zero there. This argument
requires the consistency identity **before** imposing the
actual colour evaluation. In the reverse direction substituting
the actual Taylor coefficients of $K(X+V)$ intertwines the
differential wherever the original equations hold. Indeed
$d(X+V)$ in (2) is precisely the ghost variation in those
equations, and the translation elimination is unique. The same
argument works for a quotient preserved by the differential.

## Filtrations

For a row assigned $i$ let $t=i+$ the number of explicit $X$
arguments, leaving the $V$ arguments uncounted. This $t$ is
a count, unrelated to the wall coupling. A coefficient
differential increases $t$ by one. In detail the equation for
a field with $h=i+r$ uses the right hand side at $h+1$ vectors
and Taylor degree $r$. A contact from a label at $x$ vectors
with $r'$ old flags, cutting $u$ of these and supplying $a$
new $V$ and $b$ new $X$, satisfies
$$
 h+1=x-u+a+b,\qquad r=r'-u+a,\qquad
                 i'=x-r'=i+1-b .                                  \tag{4}
$$
Thus **smaller** assignments are possible when $b\ge2$.
First filter by determinant of the coefficient field, so the
terms using a lower determinant are separated. At the same
determinant the nontransport terms of the coefficient
differential use $i+1$. This includes gauge splitting, bracket
substitution, the $r-1$ terms of (3) and sources between
successive rows of free marks. At the same assignment the
remaining differential is ordinary operator transport on
the tests and their dual coefficients, including the $r$
vector polarizations.

The order bounds may be made finite. If $s$ counts the derivative
indices of the generator and of its $r$ vector tests, with
closed-form indices included in derivative weight, the
coefficient has vector Taylor excess $5n+r-s$ on specialization.
Terms with negative excess can be set to zero. Indeed in the
ordinary transport the value term is just $-X^j\partial_j$ on
the coefficient, and the other terms have positive $X$ jets.
This follows by integration by parts off the common translation
and uses zero divergence. The same positivity for unmarked
contact arguments was checked above. In (4) every derivative
already on a coefficient is retained and the new positive
$X$ jets have nonnegative excess. Equivalently, count index
weight in the coefficient differential, with each spatial
derivative of a coefficient adding one. A negative-excess
label can then use only other such labels, apart from common
translation on itself. On the ordinary transport page filter
the finite generators by derivative weight. A nonlinear
positive field on a test can give only translates of a strictly
smaller generator. The associated dual action is just the
linear tensor action.

For the final pure projection take first the quotient by $t>8$.
Afterward one may discard $i\ge8$ if only the primitive
through seven is needed. Indeed all coefficient differentials
of the latter labels land in $t\ge9$, even when (4) decreases
$i'$. Gauge splitting of the external test letters preserves
the field label. This second quotient still keeps the outgoing
equations at $t=8$ on all retained labels, including those with
$i=7$ and one explicit $X$. On specialization the discarded
labels start at eight. A contact at fixed $X$ cannot lower $t$.
These quotients apply to the final operator calculation.
A preceding operation that will **itself** be differentiated must
first retain the labels and equations of the variation below.

## A further variation

For a new odd vector $U$ put $X'=X+U$ with the same ghost law,
so $dU^i=-X^j\partial_jU^i-U^j\partial_jX^i-U^j\partial_jU^i$.
Hold $Z$ fixed. The new difference from the base is $V'=V-U$.
Reexpansion gives exactly
$$
 K'_r[(V')^r]=
      \sum_{s\ge r}\binom{s}{r}K_s[U^{s-r},(V')^r].                 \tag{5}
$$
The superscripts here count repeated arguments. Thus through one
new flag the shift of $K_1[V']$ is $2K_2[U,V']$ and that of
$K_2[(V')^2]$ is $3K_3[U,(V')^2]$. The factor in the first
shift is essential even if the old operation used a single
tree. Formula (5) holds on every coefficient jet by the product
rule. The identities $X'+V'=X+V$ and
$\sum K'_r[(V')^r]=\sum K_s[V^s]$ prove that (5) intertwines
the coefficient equations. Indeed their free tests are
unchanged and the variation of $V'$ is (2) with base $X'$.
Differentiation in $Z$ is differentiation in $V'$ at fixed
$X',U$, so it also commutes with the pullback. This proves
the assertion for iterated contacts and for any identity of
integrated operators on the indicated independent fields.
It does not require the primitive of such an identity to be
a contact itself.

To vary once, define the intermediate equations with one
additional allowed old flag on each relevant input. Keep
the original assignment bound one higher when the output
is needed at a fixed assignment, since the term linear in
$U$ in (5) can reduce the assignment by one. For example
the undifferentiated eighth-vector pure field can be needed
before the variation, while its first variation has assignment
seven in the final calculation. A saturated row removed by
the metric rule above is allowed to be absent when every
possible additional cut still preserves its nonmetric factor.
