# The tree on the nine-current primitive

Use the [matched solution](matching.md) at determinants nine through
eleven, with the [lower rows at ten](ten-six.md). Write $H$ for
the ninth insertion, $J=(J_0,J_2)$ for the tenth pure and
two-spinor pair and $K_0$ for the pure eleventh term. The first
two derivatives are $T,T_2$. In the [nine-current equation](nine-joint.md)
write
$$
          V=T^{[0]}J+T_2^{[0]}H,\qquad dK_0=-V
                    \quad\text{through nine vectors}.
$$
The second equation here is after solving the preceding bulk
equations. As before $\pi_j$ selects exactly $j$ cyclic factors
of Lie degree two. We need a primitive of $\pi_9 V$ that also
specifies the effect of differentiating an old vector slot.

At five vectors isolate the single exterior triple with seven old
metric currents $D$ in $J_2(5)$. Write it, with its coefficient
first, as
$$
        -4\int w\wedge B_3,\qquad B_3=[Q,F,F,F]_4 .
$$
Here $Q=[\Psi,\Psi]/2$ is the spinor bracket and $F=\partial A$
is the first gauge jet. The two-form $w$ includes all seven
current slots and their derivatives. Write $U_0[w]$ for the
[oriented derivative](../oriented.md#the-primitive) on the three
explicit entries, with the same order for an even coefficient.
The one-form $a$ will denote the coefficient of the single
fourth trace $C_4$ with seven $D$ in $J_0(6)$.

## The unvaried primitive

Allow free coefficient jets and the [Taylor equations](vector-flags.md#the-coefficient-differential).
The assigned count of a coefficient at $h$ vectors with $r$
old vector tests is $i=h-r$. In constructing the primitive
first keep the unvaried output. Up to nine vectors one can use
$$
                dU_9=\pi_9 V,\qquad
             U_9=\pi_9 U_0[w]+U_{\ge6},                         \tag{1}
$$
where every independent coefficient in $U_{\ge6}$ has assigned
count at least six. The subscript indicates a lower bound on
the assignments before the final variation, including in
terms with explicit vector sites. In particular counting just
the number of vectors in $U_9$ would give insufficient information.

Here are the details of the choice and of the operator identity
in (1).

1. On the single fourth trace in $P_8$, the single triple in
   $Z'_7$, and the $E_2$ part of $C'(6)$ on five old $D$ use
   the independent one-, two- and three-forms
   $\alpha,\omega,\eta$ of the [Cartan calculation](seven-cartan.md).
   Their assigned counts are $8,7,6$. They obey
   $\nabla\eta=\partial\omega$, $\nabla\omega=\partial\alpha$
   with $\nabla=d+\mathcal L_X$. The equation
   $\nabla\alpha=\partial\gamma$ can be included using the
   scalar of count nine there. These are operator equations
   on the five closed inputs as in the
   [support calculation](seven-support.md#the-independent-fields).
   One can use unrestricted Taylor coefficient fields before
   evaluating on the five inputs. In particular when polarizing
   the old vectors, polarize the **equations** as well.
   The tangent change $U$ has pure entry $U_0[\omega]$ and
   at six its two-spinor entry is the no-vector-site term of
   the [tangent primitive](ten-six.md#the-gauge-equation-at-six).
   Its two-spinor term at seven and higher keeps all transports.
   The change on the old slots in [equation (2)](seven-old.md#loop-cuts-on-old-arguments)
   is an operator on labels of counts seven and higher.
   Its projected boundary proof is on those independent labels.
   With $A$ now denoting the tree that replaces one vector by
   the vector $R_{(2)}$ on two metric currents, the resulting
   discrepancy and the last contact are
   $$
      \omega^\#=A\omega-\iota_{R_{(2)}}\eta,\qquad
      \pi_9(T_2^{[0]}H-T^{[0]}U)
                =-\pi_9 U_0[\omega^\#]+dU' .                    \tag{2}
   $$
   This line refers to that sector and incorporates the
   old-slot correction in $U$ and $U'$. All coefficients of
   $U'$ have assignment at least six. Indeed the spatial
   derivative proof uses $\eta,\omega,\alpha,\gamma$ and
   the old-slot operators. The tree on a coefficient is
   precisely the displayed discrepancy. The explicit site
   variations are already included. A cut on the seven-vector
   $\omega$ still has assignment six.

2. The [quintuple and remaining products](seven-rest.md)
   obey (2) with the discrepancy on the right omitted.
   For the quintuple the two assigned counts in the support
   calculation are six and seven. Its tree cannot reach nine
   metric factors on the pure primitive. The two-product
   tangent calculation uses $C'(6)$, $Z'_7$, $P_8$ and
   their metric partners, with at most three old metric
   currents. Its remaining pure contact and the contact on its
   two-spinor primitive miss nine by the cycle bounds there,
   including derivatives on the whole marks. For every
   component of $C'(6)$ use the same tangent primitive at six
   as in step 1. This is permissible since each tangent
   identity is linear in its input. There is no earlier
   four-spinor row on the [reduced solution](six-reduced.md).
   Higher paired terms use the [independent equations](nine-high.md#independent-operators),
   with labels at seven through nine and the ordered projection
   taken after the adjoints. Use the specialization of
   [the matching](matching.md) with the seventh paired
   coefficient zero. The extra equation at ten for those
   operators is used before specialization.

3. In the sum of these calculations impose
   $$
          \pi_j(J_0+U^{[0]})=0\qquad(j\ge7).                    \tag{3}
   $$
   Here $U^{[0]}$ denotes the pure entry of the combined change.
   At seven the only possible metric term of this change is
   $\pi_7 U_0[\omega]$. It takes the skew derivative on the
   triple. The other changes have fewer cycles or an intact
   higher trace. The [seven-metric calculation](seven-rest.md#the-seven-metric-change)
   proves closure of the left side of (3), before imposing
   its vanishing. The closed adjustments and the corresponding
   full pair boundaries of the [joint primitive](nine-joint.md#a-single-closed-adjustment)
   impose (3) as an equality of cochains. This argument needs
   the actual last outgoing equations at eleven, already
   available at determinant ten. In the operator calculation
   use (3) as the formula for the pure metric entries.
   It is compatible with their differentials by the same
   calculation on the indicated marks. Keep the variation of
   this formula in every tree. In particular $\pi_7J_0$ need
   not be zero.

4. Consider $T^{[0]}(J+U)$. Among the pure inputs with at
   least eight cycles the only visible one is $a\wedge C_4$.
   A tree on a lower count would need seven metric factors,
   excluded by (3). Subtract the spin metric partner of the
   pure current representatives in the two-spinor equation.
   Its loop keeps the fourth trace. The fifth row remaining
   modulo the [ninth projection exclusions](nine-spin.md#pure-input)
   is just $-4w\wedge B_3$. Indeed a single quintuple has
   level $2\cdot6+1=13$ and higher open Lie degree, and
   the product of three triples has level $2\cdot4+3=11$.
   A fourth trace is discarded at every level. The sixth
   row is zero by the identity
   $J_2(6)=J_0(6)^{(1)}-U_2(C'(6))$ and the choice above.
   The equation on the remaining triple is
   $$
                    \nabla w=\partial a-\omega^\# .
   $$
   Consequently the [two cuts](seven-old.md#the-remaining-equation)
   give $d\pi_9 U_0[w]+\pi_9 U_0[\omega^\#]$. The second
   term cancels (2), including its tree on the old vectors.

For precision, after these changes the higher two-spinor
difference is closed through nine in the ninth projection
quotient. Indeed the [old-current remainder](seven-old.md#proof-of-2)
is an excluded open triple at level thirteen, and the
[paired remainder](nine-high.md#primitive-and-projected-image)
is in the same exclusions. For the two-product and quintuple
inputs the counts in step 2 apply also to the first source
after the changes. At seven cycles the bracket on any
nonmetric pure remainder has higher open Lie degree or
retains a higher trace. These statements are identities
modulo the differential subspaces of that quotient.

This difference starts at seven. There is a direct gauge
contraction on this range that keeps the coefficient bounds in
(1). In degree twenty-four the skew count $q=22-h$ is at most
fifteen. Above level thirteen the high Clifford error at $q+1$
has level at most $q+1-4\le12$ by the
[ordered count](nine-high.md#primitive-and-projected-image).
After the singleton contraction a surviving odd path at level
above thirteen would require $q\ge15+2=17$. At exactly thirteen
use the [whole last level](nine-spin.md#the-whole-last-level).
Thus at each vector count from seven to nine one can subtract a
full boundary by first taking a gauge primitive in this quotient.
Use translation-linear point splittings (or eliminate the first
spinor momentum) before the transpose projection. They act on
test jets, leaving the assignment of the old coefficient
unchanged. Lifting the primitives and applying the formal
transpose gives a boundary on the projected contact by
$dB=-Bd_S$ for the two-to-zero hexagon $B$.

In this last operation the higher difference has coefficients
of $J_2$ of count at least seven, the tangent terms of counts
at least six, and the independent higher operators above.
Transport of the seventh or a later coefficient of $J_2$ can
introduce a pure tenth term at the next count or a lower
contact. The latter uses $P_8,Z'_7,C'(6)$ or a higher term.
The only possible cut of a vector from these inputs is the
first tree, which cannot reduce spinor number. In particular
$C'(6)$ enters only with no such cut. There is no term from
the fifth coefficient under these successive subtractions.
This proves the lower bound six including the derivatives
of every primitive. It completes (1).

## A common metric choice

The cochain $\pi_9 K_0+U_9$ is closed through nine. Its total
degree is twenty-six and it has at least eighteen skew letters.
Thus all its components and the entire outgoing equation are
present. By the [current comparison](../../projection.md#returning-to-the-bulk)
it has a closed representative at eight vectors on nine
closed two-forms. Subtract that representative by a closed
bulk change, and subtract the remaining boundary on the wall,
including its spinor variation and next contact. The resulting
choice is
$$
                      \pi_9 K_0=-U_9 .                          \tag{4}
$$
Equivalently use (1) already in the [nine-form bulk
primitive](../../../odd/through-nine.md#the-bulk-term).
For $j$ inverse gravitational slots in the closed change the
vector, form and auxiliary counts are
$$
      (h,w,m)=(8+2j,9-j,14+j),\qquad 0\le j\le9.
$$
Keep all these terms before making the forward substitution.
At $j=9$ the form count is zero, and the endpoint has
auxiliary power twenty-three. Only the $j=0$ term has power
at most fourteen. At eleven it has zero transport differential.
At twelve it changes the interior defect also by $d_2$ of
this term, where $d_2$ replaces a vector by two field strengths.
Thus (4) is a choice of the new interaction and its induced
contacts. One cannot impose (4) while keeping the previous
twelfth interior defect fixed.

## The first variation

Use the [change of base vector](vector-flags.md#a-further-variation)
in (1) before discarding any of the old coefficient fields.
Both procedures, differentiating an old vector slot and varying
a coefficient which already has one old test, are included.
For the latter one polarizes the quadratic Taylor coefficient
with factor two. One variation of an identity through nine
gives an identity through eight remaining vectors. If an
independent field is specialized only through nine as in
step 2, a discrepancy starting at ten still has at least
nine vectors after a single variation. There is no use of
its specialization in the outgoing equation of the earlier
operator proof.

A first tree can reach eleven metric cycles from nine only by
the two-current vector. The skew loop cannot do so. Since an
old slot variation lowers the assigned count by one, the part
of $\pi_{11}T^{[0]}(\pi_9 K_0,0)$ with assignment four is
exactly
$$
                         -\pi_{11} U_0[A w].                     \tag{5}
$$
The tree acting on an explicit vector site of $U_0[w]$ still
has assignment five. Variations of $U_{\ge6}$ have assignment
at least five. With the coefficient ordered first, the odd
tree acts first on $w$ in (5), so there is no permutation
of the marked block past a vector site. The inner derivative
has at most two new cycles and the tree supplies precisely
two new metric factors. Thus retaining $\pi_9$ before varying
and $\pi_{11}$ afterwards agrees with the displayed projection.
The variation of the full (4), including all terms of higher
assignment, must still be used in the independent equations.
