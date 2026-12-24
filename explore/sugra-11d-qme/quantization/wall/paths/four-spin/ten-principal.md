# The ordinary four-spinor source in the shifted sections

Use the [full matching](high-ten.md) through seven vectors. Write
$d_S$ for gauge variation with abelian spinors and transport, $\beta$
for spinor bracket substitution, $T$ for the first wall contact and
$H=(P,Z,C)$ for the **ordinary** ninth insertion through eight vectors.
Let $J_0,J_2$ be the tenth pair, and put
$$
             A=\beta J_2+(TH)^{[4]},\qquad V=R(\beta C),
$$
where $R$ is the [six-to-four hexagon](six-contact.md). Let
$\mathcal P$ assign the [principal parts](source-poles.md#principal-parts)
to the marked pairings, including the signed permutation projection.
In the shifted differential
$\mathbb D(B,Y)=(d_SB-\operatorname{pp}Y,-d_SY)$ there is a
rational section $Y_A$ with
$$
       \mathbb D(\mathcal P A,Y_A)=(-\mathcal P V,0).              \tag{1}
$$
In particular the ordinary source requires one more term to be
closed. The actual missing term is $R(H_9^{[6]})$. Equation (1)
retains its prescribed differential even before evaluating the
other terms. The matched extra eighth-row tree is separate.

## The differentiated identity

Use $\delta=d_S+\beta$ on all spinor counts, before imposing
the Jacobi identity on three spinors. Write $D_0$ for the initial
metric Jacobi defect and $D_1$ for the first wheel and tree defect,
both with the [formal specialization](../spin-contact.md#why-the-identity-is-formal).
Use the [left coefficient of an odd scalar](second-spin.md#the-signed-correction)
$\eta$ at the initial wall input $A_0$. Define
$$
 \begin{aligned}
 N_0(H)&=[\eta]\bigl(\mathcal F'_{\rm hex}(A_0+\eta H)D_0\bigr)^{[4]},\\
 N_1(H)&=[\eta]\bigl(\mathcal F'_{\rm open}(A_0+\eta H)D_1^{[4]}\bigr)^{[4]} .
 \end{aligned}
$$
Here the last operation is just the open tree bracket. An order-one
tree in $N_0$ requires a vector flag of $D_0$, which has none.
The pure and two-spinor parts of $D_1$ vanish formally by the
[small-colour test](../second-contact.md#the-hessian-terms), and a
six-spinor part would retain at least five. Thus
$$
      (\delta TH+T\delta H)^{[4]}=-N_0(H)-N_1(H).
$$
In this identity ordinary diagrams have a specified pairing of
spinor paths. To justify their independence in the specialization,
first take a sufficiently large orthogonal dimension divisible by
eight. Expand each paired path in exterior words of bounded even
degrees. Test on two even exterior words of the same respective
degrees in a specified pairing, leaving their labels arbitrary.
The specified pairing gives two spin traces, and each other
pairing gives one. At the highest power of chiral dimension in
the coefficients this detects the specified pairing by the
nondegenerate scalar Clifford forms. The corresponding labelled
metric diagrams are independent in the stable range, including
metric links between the exterior groups. Polynomial dependence
on the orthogonal dimension and exponential separation of the
powers of spin dimension give zero at this highest power.
Descending proves the formal identity. Momentum and slot
projections are independent of the two dimensions.

Through seven vectors the zero-, two- and four-spinor equations
of $H$ hold even at the [eighth row before tracing](eight-four.md#a-local-choice-through-eight)
needed in a lowering tree.
Thus $(T\delta H)^{[4]}=R(\beta C)$. Put
$\mathcal J=d_S\beta+\beta d_S$, so $\mathcal J$ inserts the
three-spinor Jacobi expression into a spinor slot. Its signs
are fixed by this anticommutator. From $d_SJ_2=-\beta J_0-(TH)^{[2]}$
in **all** grades and $\beta^2=0$ we obtain
$$
        d_S A=\mathcal J(J_2)-N_0(H)-N_1(H)-V .                  \tag{2}
$$
All evaluations here use the full coefficients. In particular
$(TH)^{[4]}$ evaluates correctly. A closed spin component in it
must use both flags of a marked spin pair and at most five
ordinary actions. In $Z,C$ the pair is a metric or one skew
action. All crossed paths act by ordinary Clifford multiplication.

## The rational Jacobi insertion

Use the [two rows](bundle.md#the-two-surviving-rows). For at most
eight independent skew labels there are no global sections and
evaluation on sheaf degree one is injective. Indeed the first
possible row-one generator needs nine paths. In addition a
global section with at most eight nonempty paths is zero even
with arbitrary spectator labels, since every path quotient has
line degree $2p-18<0$ for this path count $p$.

First take the Jacobi tensor itself with its three incoming
spinors and the fourth spinor paired by the invariant metric.
Take its principal parts on the three pairings before inserting
any other matrix or derivative. The sum of evaluated residues
in the physical extension vanishes by the actual exceptional
Jacobi identity. Equivalently, before projecting permutations
the tensor on four Dirac arguments vanishes on four positives
and four negatives. Project by the even chirality flips to kill
mixed blocks. The resulting principal parts have the unique
rational preimage with zero matrix labels. These flips commute
with each skew action.

To insert this rational tensor into the two-spinor coefficient,
keep the old matrix on the fourth slot and act by its Clifford
operator there. Every even Clifford word is a polynomial in
plane actions. The four skew actions are global operators on
the [coefficient bundle](bundle.md#the-bundle-of-formal-coefficients),
including its twist. Their single-slot Clifford identities
hold formally: in each local frame they are the ordinary
Clifford operators on that slot, and one may check the identities
on each bounded number of labels in large dimension before
specialization. In particular this prescription respects all
Clifford contractions. On the principal parts these actions
agree with acting on the slot first, by the commutator formula
for empty bridges. Use the momentum of the triple as the sum
of its three momenta. Sum the marked positions with their
signs and make the final signed projection. Denote the result
on an arbitrary two-spinor coefficient $J$ by $Y_{\mathcal J}(J)$.
Then
$$
 \operatorname{pp}Y_{\mathcal J}(J)=\mathcal P\mathcal J(J),
 \qquad d_S Y_{\mathcal J}(J)=Y_{\mathcal J}(d_SJ).
$$
For the second identity the rational tensor is invariant under
the common skew action. This follows either from equivariance
of its unique lift, or by applying the common action to it and
using uniqueness with a single label. On a derivative of the
triple each of its three gauge insertions shifts the same
total momentum, so the sum is the single outgoing skew action.
The vector factors likewise add to the total momentum. Splitting
and transport on the old arguments are carried along. This is
precisely the product rule for an even insertion. No uniqueness
with all the labels of $J$ has been used.

On $J=\beta J_0$ the result is zero. Indeed $\mathcal J$ varies
the new bracket by $[Q,Q]=0$ with $Q=[\Psi,\Psi]/2$ even.
The old skew slot of the bracket may be tested by one arbitrary
skew matrix, with derivatives moved off the whole bracket.
The rational section has zero principal parts and at most one
nonempty path, hence vanishes before restoring that slot.

## The two Hessians

For a Hessian of $H$ let $k$ be its number of old spin pairs
and $d$ the number of spinor flags cut. Regard each skew cut as
testing against one independent skew matrix. Also keep one
independent skew matrix for each old pair on which an action
occurs. If two pairs are contracted via their old coefficient,
insert the resulting bilinear tensor on these two matrices at
the end. This includes $[Q,Q,F,\ldots,F]$ with the two original
brackets, including their metric contractions. The same procedure
works on every jet of a whole product by polarization. It changes
no spinor orders. Joining the test labels to their old coefficient
can only join paths or leave them separate. It cannot increase
the number of free exterior ends.

For $N_0$ the two external spinors of $D_0$ require
$n=2-2k+d$ additional external spinors among the four ordinary
sites of the hexagon. Two internal spinors at $D_0$ are
compulsory. The number of active skew labels is at most
$4-n+2-d+k=4+3k-2d$. The possible counts are
$$
 \begin{array}{c|r|r|r}
 k&d&n&\text{label bound}\\\hline
 0&0&2&4\\
 1&1&1&5\\
 1&2&2&3\\
 2&2&0&6 .
 \end{array}
$$
The choice $(1,0)$ with zero additional external spinors
cannot connect two skew flags to the spin edges at $D_0$.
If both returns to $D_0$ form a single spin path, the other
mark has one internal joined pair and the four ordinary sites
have no external spinors. The returning kernel has at most
five actions. Its skew part vanishes against $D_0$ by the
[plane sum](jacobi.md#contraction-with-the-jacobi-tensor).
Otherwise every return ends on an external spinor. These are
open products on slots of the Jacobi tensor and they evaluate
to zero on the physical component even for the independent
test labels.

In $N_1$ the open bracket either cuts a spinor of $Z$ with one
of $D_1^{[4]}$, or a skew slot of $P$ with one of that defect.
There are at most two other slots of the defect and at most
one active matrix of $Z$. The defect itself has its actual
evaluation since a wheel with external spinors has only open
spin paths. Its actual value is zero. In both Hessians the
sums of evaluated residues therefore vanish. By the small-label
comparison there are unique rational primitives on the test
labels. Restore the coefficient afterwards. Write $Y_0,Y_1$
for the resulting rational sections. Their path counts are
at most six and three respectively. They preserve the relative
conditions on the ordinary jets: in a hexagon a constant
ordinary insertion loses a time direction, independently of
the marked tensors, and $D_1$ is relative by the same
[constant insertion test](../../heat.md#relative-tests-in-the-wall-operation).
The rational lifting acts on the colour factors alone.

## Closing the rational equation

Take $Y_A=Y_{\mathcal J}(J_2)-Y_0-Y_1$. Its principal parts
are $\mathcal P(d_S A+V)$ by (2). Thus $d_S Y_A$ is a global
section, since $d_S V=0$ on the
[ordinary marks](six-contact.md#the-source-before-evaluation).
Its first term is
$$
     Y_{\mathcal J}(d_S J_2)=-Y_{\mathcal J}((TH)^{[2]}).
$$
This has at most eight paths. For a hexagon use the previous
count with five ordinary sites, hence $5+3k-2d$ labels. Now
$(1,0)$ is also allowed with the untouched old pair. For the
trees there is a metric pair or an untouched old pair.
The other two derivatives have at most seven paths, because
one skew action adds at most one path, splitting preserves
their count and transport acts only on the jets. Consequently
$d_SY_A=0$ by the negative degrees. This proves (1)
without imposing any vanishing hypothesis on the gauge
cohomology of the full coefficient sheaf.

## Restoring the metric terms

Return to the [same lower solution](six-reduced.md). In that
calculation write out the nonmetric substitution as
$\beta-\beta_D$, reserving $\delta$ here for the entire order-zero
differential. There $Y$ is the six-spinor coefficient at nine,
and the metric replacements are
$$
      Y-Y'=P^{(3)}+(Z')^{(2)}+(C')^{(1)} .
$$
The free product calculation gives on these ordinary pairings
$$
        d_S(Y-Y')=-\beta C+(\beta-\beta_D)C'(6)
                   \qquad (h\le7).
$$
Indeed the three abelian variations replace one spin metric by
the skew variation of its original metric current. The remaining
transport terms cancel the substitutions away from that slot on
the two preceding rows. These cancellations precede any identity
between different spinor pairings. Applying the odd six-to-four
hexagon therefore gives
$$
 \mathbb D\big(\mathcal P(A+R(Y-Y')),Y_A\big)
       =\big(-\mathcal P R((\beta-\beta_D)C'(6)),0\big).           \tag{3}
$$
To see this on the principal parts, take the ordered simplex
identity on the two traced flags before the signed projection.
The other four flags retain their original paths. It gives
$d_SR(Y-Y')=-R d_S(Y-Y')$. The principal-part map intertwines
$d_S$ separately for each resulting pairing. A closed path has
at most six skew actions, so the ordinary scalar trace also has
the required evaluation.

The right side of (3) is supported only at six and seven vectors.
The zero-vector part of the hexagon on the four free products
enters at six, the one-transport part at seven. The homogeneous
piece of $Y'$ has not been dropped from the pending equation.
The check of the contraction of the left side must still include
the signed Hessian and the eighth-row tree.

Run `python3 -IB ten-principal.py | cmp - ten-principal.log`
for the two circle enumerations, the open cuts, pole factors and
skew returns.
