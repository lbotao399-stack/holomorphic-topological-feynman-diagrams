# Three point maps into the outgoing triple

Use $\partial$ and $I$ from the [outgoing calculation](outgoing.md).
Here $G$ on ordered principal parts includes finite residue, the
paired projections and the full Dirac trace. On ordinary paths
it means the sum over placements with scalar trace $128$. Write
$R$ for the six-to-four hexagon, $T^{[2]}X=T^{[2]}(0,X)$ on
a single two-spinor input, and likewise $T_2^{[0]}X$.
Let $A$ denote the [vector-lowering tree](high-ten.md#the-remaining-tree-on-the-paired-residue)
on any number of spinors. It consumes one vector and inserts
two pure metric currents. On shifted sections put
$$
                 \widetilde A(B',Y)=(AB',-AY).
$$
In particular $\{\mathbb D,\widetilde A\}$ acts on each
component by $\{d_S,A\}$, where braces denote the sum of the
two compositions. It has vector change zero, since
$\{d_g^S,A\}=0$ by gauge closure of the two metric currents.

## A low meromorphic comparison

For the ambient calculation allow a principal part at infinity
and a meromorphic rational component there, subject on both to
the same [two low grades](ten-grade.md#two-orders-at-infinity)
as on constrained rational sections, using signed orders
on pole terms. Precisely, require the infinite principal part
to be represented by its low Laurent polynomial and require
the rational component to be low on the full expansion.
This is a complex. Indeed the two local filtrations are
preserved at every signed order, and the principal-part map
on a low section has low pole. Keep the pure second rotations.
The finite-pole terms are unrestricted.

The original $G$ using **finite** residues is still a chain
map of odd degree in the two-spinor quotient. For $Y$ with
either $g_i\le6$, the finite residue from $\operatorname{pp}Y$
is minus its infinity residue degree by degree. The indicated
output has $17-g_i+2u_i$ ends, where $u_i$ counts transverse
derivatives on that pair. Thus it either has odd degree or
cannot be traced and is discarded when left external, by
the [signed end calculation](contact-match.md#moving-the-pole).
The other parts of the chain identity use only the ordered
simplex. Also $BG=0$. The auxiliary actions preserve the
low conditions, with the same splitting in each finite pole
and jet bound as before. Hence the ambient operators defining
$I$ can be chosen on this enlargement and restricted to the
original complex. No enlargement is made in the calculation
of the seventh transport image.

Let $\mathcal P$ put ordinary paths in principal parts without
moving the poles. Define on arbitrary two-spinor tensors
$$
                \widehat\beta X=(\mathcal P\beta X,Y_{\mathcal J}(X)).
$$
By the [rational Jacobi insertion](ten-principal.md#the-rational-jacobi-insertion)
and [avoiding-pair bound](finite-pair.md#arbitrary-tenth-bracket-and-the-old-metric-replacements)
this belongs to the low meromorphic complex and
$$
 \mathbb D\widehat\beta=-\widehat\beta d_S,\qquad
 \widehat\beta\beta=0,\qquad G\widehat\beta=G\beta .
$$
In the last equality the extra pole moved in the finite
calculation already has zero contact. If finite poles are
wanted for this operator, write $L(X)$ for the Laurent move
and add $\mathbb D(0,L(X))-(0,L(d_SX))$. The second term
keeps the chain identity.

## The maps

On two-spinor coefficients $X$ of grade $m-l\ge7$ take
$$
                        (0,-T^{[2]}X,\widehat\beta X).            \tag{1}
$$
On four-spinor inputs $C$ in the finite principal parts with
zero rational component, write $U=G C$ in **all** grades and
take
$$
 \left(T_2^{[0]}U,\quad T^{[2]}U+G\widetilde A C,\quad
                   -\widehat\beta U-\{\mathbb D,\widetilde A\}C\right).
                                                                    \tag{2}
$$
On ordinary three-bracket pairings $W$, allowing derivatives
on the whole bilinears and products, take
$$
                        (0,0,(\mathcal P R W,0)).                 \tag{3}
$$
The input of (3) can use closed skew currents and all their
jets. In (1) and (2) the first two-spinor derivative acts
before dropping any Clifford grade of its input.

Each map has nonnegative change of vector count, and on
gauge-closed point inputs with respectively $15,10,9$ skew
letters its zero-change part has zero image under $I$.

To prove this, use the two identities on an arbitrary full
two-spinor input $X$,
$$
\begin{aligned}
 dT_2^{[0]}X+B T^{[2]}X
             &=-T_2^{[0]}d_S X-T^{[0]}(B X,0),\\
 d_ST^{[2]}X+G\widehat\beta X
             &=-T^{[2]}d_S X-\beta B X.
\end{aligned}
$$
The first is the [pure second derivative](../second-contact.md).
The second is the [first derivative](jacobi.md#the-differentiated-identity)
with its Jacobi Hessian discarded only in the **output**
quotient. The plane cancellation uses arbitrary returning
matrices. In (1) $BX=T_2^{[0]}X=0$ by the
[parallel bound](four-arms.md#the-two-loop-cutoff), also on
$d_S X$. Hence (1) anticommutes with the differential.
The only possible lowering term $A X$ vanishes in the quotient.

In (2) $B U=0$ before any quotient, and $d_S U=-G\mathbb D C$
in all grades because the input has only finite principal parts.
The three components after applying $\partial$ are
$$
 \begin{aligned}
 &-T_2^{[0]}d_S U,\\
 &-T^{[2]}d_S U-G\mathbb D\widetilde A C
                              +G\{\mathbb D,\widetilde A\}C,\\
 &\widehat\beta d_S U-\mathbb D\widetilde A\mathbb D C.
 \end{aligned}
$$
These are exactly (2) on $\mathbb D C$. The sole lowering term
is $A G_0 C+G_0\widetilde A C=0$ by the two disjoint cuts.
At zero vector change retain both $A G_1$ and $G_1\widetilde A$
in this calculation. The third component includes the
commutator with transport.

In (3) every cut leaves at least one whole bracket pair. Thus
the principal part at infinity is low and the finite contraction
is the ordinary one. This gives zero by
[exchange](six-contact.md#the-source-before-evaluation) with
all placements. By the simplex identity $d_S R=-R d_S$.
The inputs of interest are the gauge cocycles made out of the
[three-bracket marks](three-seven.md) with whole derivatives.
For these, positive vector transport stays in the same space.
This suffices for (3) on gauge cycles and through one new
vector.

## Passing to point actions

Use free total momentum before multiplying by the spectator
vectors. For the loop terms all momentum on the cut flags is
fixed by the unmarked inputs and the cycle currents. The sum
entering the mark is unchanged. This gives translation
linearity, also for the theta by the
[arm formula](four-arms.md#the-heat-determinant). In particular
no loop in these expressions differentiates an old vector slot.

For (2) there is a vector cut to check. Write $A X=Y_D$ for
the vector supplied by two pure metric currents. Its transport
is $d_X Y_D=-[X,Y_D]$ by closedness and the fixed volume.
With $d_X X^i=-X^j\partial_j X^i$ this gives
$$
 \{d_X,A\}X^i=d_XY_D^i-Y_D^j\partial_j X^i+X^j\partial_jY_D^i=0.
$$
On skew and spinor fields the commutator is their variation
by $-Y_D^j\partial_j$, prolonged to all derivatives. Keep
the value of $Y_D$ as well as its positive jets. For instance
on the derivative of a scalar field $a$ this gives
$-\partial_i(Y_D^j\partial_j a)$. This full evolutionary
variation commutes with total translations and leaves the
old vector factors in place. In $A G_j+G_j\widetilde A$
the two cuts on an old vector cancel, leaving just substitution
in the explicit vector slots of $G_j$. Thus the zero-change
terms are translation-linear point maps with no operation
on any spectator vectors.

To test the identities at a point multiply the insertion by
a scalar test with arbitrary holomorphic jet, held fixed
under field variations. Use a holomorphic polynomial near
the tested point, cut off away from the supports of the
external fields. In the local [heat identity](../../heat.md#the-two-identities)
the antiholomorphic derivative of the cutoff is absent on
the coincidence locus. At the symbol level the test supplies
an arbitrary momentum at the mark. For every graph take
that mark as the grounded vertex of the current equations.
All cut currents are then determined by the sources at the
other vertices. In particular, for a bivalent mark of the
theta its **whole** site momentum, including the test, equals
minus the sum of the seven other site momenta. At a trivalent
mark the other eight sites fix the sum instead. Each monomial
in an old cut jet uses the incoming current for that very
flag. No derivative of the test is needed. This argument
persists under nesting: an inner mark is itself the marked
density of the outer operation. Equivalently one writes the
tree derivative as a prolonged variation before integration
by parts.

Thus the same undifferentiated test multiplies both sides.
Its freely eliminated momentum leaves an identity on the
other jets with no conservation condition. This identity
includes the value of $X$ acting on the old fields.
In vector degree one, terms with the value of $X$ cancel
by translation linearity of the zero-change part. The extra
vector in a loop has positive order by the relative test.
A tree of strictly positive vector change could enter this
degree only on an input with no old vector, where it is zero.
This proves the positive point identities without discarding
the value of the substituted $Y_D$ on one factor of a product.

Taking zero new vectors proves the point triple equations.
Taking one shows equivariance modulo point boundaries, since
the one-vector part of each map provides the homotopy.
Translation splitting applies to the gauge cycles of the
first two input spaces by the scalar and spinor adjoints.
For (3) use the free module of the marks, old currents and
their whole jets, or its image with the
[half-density splitting](three-seven.md#a-quotient-of-the-actual-gauge-group).
Each input has only covariant spatial indices. The determinant
gains to the pure output are respectively two, three and
three. The [degree-zero test](outgoing.md#a-source-test-with-the-unknown-lifts-eliminated)
therefore kills each projected image. No ninth transport
equation on the specialized inputs is required.
