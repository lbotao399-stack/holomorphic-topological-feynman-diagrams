# The pure eleventh source induced by the two-mark primitive

Use the [two-mark primitive](two-mark.md) $U=(U_0,U_2)$ in the
[third-contact calculation](two-fourths.md), with its spin metric
completion. The first pure contact $T^{[0]}U$ has at most nine
nonempty cyclic traces, **before** projecting to cyclic Lie degree
two. Together with the [direct second-contact bound](ten-pure.md#direct-contact)
this gives the same upper bound through nine vectors on the pure
eleventh term
$$
                   T_2^{[0]}H_9-T^{[0]}U
$$
on these marks. Its projection to nine metric factors vanishes by
the two-mark calculation. Here the count on $T^{[0]}U$ also rules
out ten cycles with a fourth trace.

## A symmetric trace between two slots

Use the [auxiliary operators and transpose convention](operator-chain.md).
For an adjoint scalar $A$ let $u,v$ be the even skew-adjoint and odd
operators there. For this test require the colour tensor of each
entry of either operator to be one symmetric trace of its two
slots and $j=2$ or $4$ independent skew arguments. Its coefficient
and the $j$ arguments have arbitrary external momenta and are frozen
throughout this test. Transposition respects this property. Thus
$u(A)$ or $v(A)$ with its $A$ uncut is a single symmetric skew
matrix on $j+1$ arguments, including every derivative placement.

Let $S'$ be the two-spinor part of the oriented wheel derivative
on either of the blocks
$$
       \begin{pmatrix}u&0\\0&0\end{pmatrix},
       \qquad
       \begin{pmatrix}0&-v^\dagger b\\cv&0\end{pmatrix}
$$
in the notation of the auxiliary calculation. Write $B$ for the
spinor-to-pure hexagon. Then $B S'$ has at most four cycles on
the active letters, including the $j$ arguments in the tensor.

Indeed apply the [second derivative identity](../second-contact.md)
to $I_u=\frac12\langle A,u(A)\rangle$ or
$I_v=\langle Q,v(A)\rangle$, $Q=[\Psi,\Psi]/2$. Use the
[unrestricted heat identity](../../heat.md#the-two-identities)
before the constant-gauge and positive-jet tests. Polarize each
frozen argument as a formal holomorphic coefficient
$e^{p\cdot z}$ times a fixed matrix or scalar. There is no
propagator or bracket on this coefficient. Its free wall
$\bar\partial$ is zero and its momentum $p$ enters total momentum
conservation and every integration by parts. Equivalently use
holomorphic germs at the contact, since the identity is local
and polynomial in the jets. Differentiation in this insertion
therefore leaves the same order-two identity. The Hessian
exclusions there use only the spin valence and lower background
defects. They require no gauge invariance of the insertion.
Include every polarized matrix among the external skew labels
in the [large-dimension independence test](../spin-contact.md#why-the-identity-is-formal).
We count the other terms in
$$
        d T_2^{[0]}I + T^{[0]}T^{[0,2]}I
                                    +T_2^{[0]}\delta I=0 .
$$
No count includes the independent scalar coefficient.

* $T^{[2]}I_u$ is the first marked block. In $T^{[2]}I_v$
  the mixed cut gives the second block. A cut on both spinors
  leaves $v(A)$ as one skew label. Two ordinary off-diagonal
  actions supply the external spinors. At most three ordinary
  skew labels and five more after applying $B$ give at most
  $\lfloor(1+3+5)/2\rfloor=4$ cycles. Neither input has a vector
  for the first tree.
* $T^{[0]}I_u$ is a skew loop with one double cut of one trace.
  It gives at most two cycles. $T^{[0]}I_v$ has one marked
  matrix and at most five further actions, hence at most three
  cycles. The next skew loop adds at most one. The next tree
  can add two, but on $I_v$ requires a transport at the first
  loop and hence at most $\lfloor(1+4)/2\rfloor=2$ first cycles.
* In $T_2^{[0]}$ on $I_u$ or its pure variation, an open tree
  preserves one trace and adds at most two metric spectators
  from the seven-letter vertex. A bulk tree on a transport in
  the variation adds at most three. The open forest has at
  most one additional component. A skew theta adds at most
  two cycles. In a spin theta both cuts on the mark are skew,
  so the two endpoint labels on the spin arms are connected
  through the single cut trace. There are at most three cycles
  before making this connection, by the
  [parallel-arm bound](../theta-contact.md#the-two-spinor-arms).
  In each ordering of the cut word its two index lines can
  split one cycle at most. These bounds include two cuts on
  a commutator.
* On $I_v$ or its variation only a theta can consume the two
  spinors, and the term with four spinors is absent from the
  pure operation. Move all derivatives off the whole $Q$. At a
  bivalent mark the coefficient paired with $Q$ is a single
  skew matrix, giving at most $\lfloor(1+7)/2\rfloor=4$ cycles.
  In detail $dQ$ is a commutator or transport of $Q$, and $dA$
  uses a commutator or transport in this term. At a trivalent
  mark the third cut connects the two spin endpoints through
  the one trace, possibly with additional commutators.
  Again the two-arm bound gives at most $3+1=4$. A variation
  of $I_u$ inserting $Q$ has exactly this same form.

The differential on pure output preserves the cycle count.
These estimates prove the assertion on $B S'$.

For the [single orientation](two-mark.md#two-spinor-term-of-the-primitive)
let $M$ be the odd marked operator, using a left odd parameter if
necessary. In the [simplex formula](../oriented.md#the-simplex-identity)
reverse the cycle at site zero. The incoming current changes by
$y\mapsto-y-p_0$, with $p_0$ the marked momentum, so the incoming
currents are the negatives of the old outgoing ones. This is
precisely formal adjoint, also on the frozen coefficient jets.
Negation of the five-form and reversal of all six simplex vertices
give $(-1)^{5+15}=1$. Reversing the six odd entries and cycling
the mark into place gives $(-1)^{15+5}=1$. The five skew-adjoint
background entries give $(-1)^5=-1$. Thus
$$
      \mathcal W'_{\mathscr R}(M)
           =-\mathcal W'_{\mathscr R}(M^\dagger)
           =\tfrac12\mathcal W'_{\mathscr R}(M-M^\dagger).
$$
For the single upper block $-kb$ with $k$ even, the lower block of
$-M^\dagger$ is $-ck^\dagger$ by $b^\dagger=-c$. With an odd left
parameter $\epsilon$ take $v=\epsilon k^\dagger$. The two blocks of
the auxiliary mixed mark are then $-\epsilon kb,-\epsilon ck^\dagger$.
The full estimate therefore applies to the one orientation without
assuming $k=k^\dagger$. The skew block uses the same projection.

## Substitution

Now restore all derivatives on the marked arguments and the old
metric currents. Write $s\le4$ for their number. $U_0$ has at
most seven cycles, so the pure tree and skew hexagon give at
most nine. Its spin metric replacement leaves at most six old
cycles and a scalar spin matrix. It contributes at most eight.

In the mixed or skew block of $U_2$ with two intact odd labels,
at most four further ordinary skew actions and five from $B$
give at most $s+\lfloor(2+4+5)/2\rfloor\le9$. The other
mixed or skew blocks with an intact fourth trace are exactly
the operators just tested. The mixed block on $[Q,Q,F,\ldots,F]$
has two slots from the two $Q$'s. The skew block on the gradient
of $[Q,F,\ldots,F]$ has one slot from $Q$ and the other from
the varied $F$. The remaining $j$ explicit arguments are the
skew first jets $F=\partial A$. There is at most one old
fourth trace besides the $s$ metric currents. Thus the bound
is $s+1+4\le9$.

Finally a skew derivative leaving a whole $Q$ gives one matrix
on its spinor pair. Without a fourth trace there are at most
six remaining cycles by [the two-mark count](two-mark.md).
With an intact fourth trace this derivative acts on an explicit
$F$ in the gradient of $[Q,Q,F,\ldots,F]$. The two index lines
of the cut give at most two traces **including** the trace
containing $Q$. Thus at most $s+1+1\le6$ closed cycles remain.
The spinor hexagon adds at most $\lfloor(1+5)/2\rfloor=3$.
This proves the bound on the full primitive.
