# A fixed primitive octic at the first order

Restrict to the two primary fields and the constant odd field $B_{0,2}$. Remove its leftmost factor, of length $-5$. Count $A,b,B_\mu$ with lengths $1,1,3$ and weights $0,2,4$. An order-one correction has length ten and weight five. At order zero the only possible extra term is an invariant in $\Lambda^8(\mathfrak e_8\oplus\mathfrak e_8)^*$, which is zero.

## Integration at weight five

Resolve total momentum with $h$ exterior letters of weight one and length $-1$. In an ordered product with any unrestricted gauge factor, substituting the total momentum for that gauge momentum gives a free module over total momentum. Positive translation homology then vanishes. Finite symmetry and invariant projections are exact. In the remaining products the following are upper bounds, including the possible Koszul shifts of the closed forms.

| Fields | Total form degree | Possible positive $h$ at weight five | Total length |
|---|---:|---:|---:|
| Vacuum | 0 | 5 | $-5$ |
| $b$ | 2 | 3 | $-2$ |
| $b^2$ | 4 | 1 | 1 |
| $B_\mu$ | 4 | 1 | 2 |

Indeed a closed $r$-form gives the $r$th momentum syzygy. Tensoring the free Koszul sequences shifts positive homology by the sum of the form degrees. Alternatively, even without these shifts, the total length of any such product is at most $3-h$. The kernel of the projection to the ordinary integrated complex has precisely the positive homology on the translation-first page. Its cohomology vanishes in lengths above two. This proves the comparison at lengths nine through eleven.

## First-order class

Take the gauge differential $Q_0$ first by filtering by $h$ plus the number of primary fields. The determinant alternates the five derivative, form and exterior positions. Hence the only gauge letters are $A$ and $dA$. Two derivatives on one gauge vanish by symmetry. A derivative on $b$ or $B_\mu$ vanishes by closedness. The $dA$ labels behave symmetrically.

For a finite coefficient module, contraction with an orthonormal compact gauge basis multiplied by its coefficient action has anticommutator with the ordinary Chevalley–Eilenberg differential equal to the coefficient Casimir. Indeed the action on the exterior letters cancels the commutators of the coefficient actions by invariance of the metric. This contracts every nontrivial coefficient summand. On trivial coefficients the differential on invariant exterior forms is zero, since twice the differential is the sum of exterior multiplication by the dual letters followed by their infinitesimal actions. The common differential sign is immaterial.

For one factor, the invariant exterior powers through degree sixteen have dimension one precisely at $0,3,15$. The symmetric powers through degree five have dimension one precisely at $0,2,4$. The script computes these using Newton identities, multiplying by each Adams character by reflection of the shifted weights. Thus the first page has two copies each of the degree-three and degree-fifteen exterior classes, together with the two quadratic currents $D_i$, and the two odd forms $b,B_\mu$. A class has total length equal to the sum of the degrees in this table minus five.

| Letter | Degree | Weight |
|---|---:|---:|
| Degree-three exterior class | 3 | 0 |
| Degree-fifteen exterior class | 15 | 0 |
| $D_i$ | 4 | 2 |
| $b$ | 3 | 2 |
| $B_\mu$ | 7 | 4 |

At weight at most five the positive-weight letters supply degree at most eight. The two degree-three classes supply at most six. At lengths nine through eleven the only entries, given as (length, exterior degree, dimension), are
$$
                       (9,1,3),\qquad (10,5,2).
$$
The second entry is at maximal filtration five, so no differential enters it. There is no outgoing target. The integrated cohomology has dimension two at length ten and dimension one after exchange. Projection to exterior degree five extracts the bottom component of a total descent.

For the adjoint octic, use $-\operatorname{CS}(\operatorname{Tr}_{\rm ad} X^8)/8!$ in the totalized convention of [the transgression](../descent.md#the-ordered-disk-and-its-transgression). In form degree zero the coefficient of $\operatorname{Tr}_{\rm ad}(A^{15})$ is
$$
   -\frac{8}{8!}\int_0^1 t^7(1-t)^7\,dt=-\frac{7!}{15!}.
$$
Use $X_i=E_{i,16}-E_{16,i}$ for $1\le i\le15$, with $E_{ij}$ the matrix units. Every ordered trace on the rotation algebra vanishes by reflecting the first axis. On the half-spin summand use $\gamma_i\gamma_{16}/2$ with Clifford squares one and $\gamma_1\cdots\gamma_{16}=1$. Anticommuting the fifteen final factors gives
$$
   \operatorname{Tr}_{\rm ad}(X_1\cdots X_{15})
     =\frac{128(-1)^{105}}{2^{15}}=-\frac1{256},
   \qquad
   -\frac{7!}{15!}\,15!\left(-\frac1{256}\right)=\frac{315}{16}.
$$
Here the trace arguments denote the adjoint actions. The other half-spin orientation reverses the sign. This detects exactly one class per simple factor.

## Fixing the pure-gauge disk

A mixed correction cannot change the primitive coefficients while keeping the integrated pure-gauge part fixed. For this assertion project $b,B_\mu$ to zero and impose $D_1=D_2=0$. This is a chain quotient since both disk variations vanish there. Before truncating to form degree five, work in $\Lambda(A)\otimes\operatorname{Sym}(dA)$ with horizontal differential taking $A$ to $dA$. The reverse derivation taking $dA$ to $A$ has anticommutator counting all letters. Only constants survive.

The two quadratic currents form a regular sequence since they use disjoint sets of polynomial variables. In coefficient order $L_i=B_i(A_i,dA_i)/2$ has $dL_i=D_i$. The totalization sign only changes the choice of primitive. Quotient by $D_i$ one at a time. In the short exact sequence for multiplication by $D_i$, this multiplication induces zero on cohomology, and the connecting map takes a class multiplied by $L_i$ back to that class, up to the grading sign. Thus the horizontal cohomology after both quotients is the exterior algebra on $L_1,L_2$, in total degrees $0,3,6$. Invariants commute with this calculation.

If a combination of the two octic descents equals a mixed correction up to an integrated boundary, its form-five term in the quotient is $Q_0 G_5+dK_4$ (absorbing totalization signs). Subtract the full total differential of these two components. The surviving form-four term is horizontally closed of total degree fifteen and hence horizontally exact. Repeat down to form degree zero. At zero there is no horizontal preimage, so the original bottom term was $Q_0$-exact. The currents have positive form degree, so this last assertion is in the ordinary constant gauge complex. The two rotation tests on the separate factors force both coefficients to vanish.

## Exact changes

Two integrated order-one solutions having the same two descent coefficients differ by $(Q_0+\delta)G$ for an integrated generator of length nine before restoring $B_{0,2}$. At weight five the only possibility with two contractible flags is $b^2 A^7$ with one derivative. A derivative on a gauge leaves $b\wedge b=0$ by oddness. A derivative on either two-form gives $db=0$. These exhaust that case. If lifted off the restricted complex, the term containing $db$ still vanishes after restriction on every internal or external flag by transversality. Higher primary counts exceed weight five.

Restore the constant in $G$, giving length four. The signed marked identity of [the top disk](../top.md#the-correction-at-higher-orders) changes the interaction by $\mathbf Q_I G$ or its negative and preserves the equation through the same order. Every quadratic term in this change contains the square of the constant. The leading change is exactly the prescribed one and nothing changes at $B_{0,2}=0$.

## Pure fifteen-gauge terms

Count only contractible closed flags in $m$. Pure output at three gives the sum of $2n_i-m_i$ over all vertices equal to $6-2L$ for loop number $L$.

* A tree uses the gauge and disk variations, an open sewing of the first marked disk to an ordinary seven-gauge term, or a closed sewing of two order-two terms. An external bracket dies by the excess-one comparison in [the three-column calculation](../three.md). A separate metric leaves thirteen slots, and [the fourth-order calculation](../fourth.md) gives only forests or terms containing a bracket in those slots. An ordinary order-two linear closed term has four or six gauge fields, hence is a metric forest. These tests cover all the trees.
* A one-loop graph is a hexagon, so $m\le2$ at each vertex. For the first marked disk and two opposite first primary disks, the marked site has two internal slots. Either a bracket is wholly external or six unbracketed colours are symmetric, exceeding width five. For a marked order-two term with one or two closed flags, one or two opposite primary disks complete the cycle. Each has one open line reaching a cubic, producing an external bracket. Two sites with two flags each cannot have two parallel edges inside a connected hexagon.
* In the remaining marked order-two wheel, the five adjoint actions commute modulo external brackets. Their product is skew, killing a symmetric contracted pair. Sewing different factors of a metric and octic forest joins them into another such forest. Sewing in one octic leaves at least six untouched symmetric branches. Sewing in one metric leaves a trace with an odd number of commuting skew factors, since untouched factors must have even length. The only possible source is the two-row colour $(6,6)$.
* With two loops, only the first marked disk and ordinary cubics fit the count. A figure-eight needs two cycles each of length at least six, exceeding the eleven edges. In a theta only a marked endpoint survives the bracket and width tests. The unpaired internal arm contributes $2$ as spectator and $-10$ as a derivative, in the colour orientation of [the direct calculation](primitive.py). Conservation sums the three arm momenta to give the three weights $16,10,10$. The three-loop count has zero available for the marked site and is impossible.

## Independent replay

Run these commands in this directory with Python 3.10 or later. They use only the standard library.

    python3 -IB first.py | cmp - first.log
    python3 -IB independent.py | cmp - independent.log

The first calculation also checks that colour $(6,6)$ has multiplicity one against the alternating determinant square on twelve balanced momenta. Its character is the difference of the six-subset and five-subset characters. The second calculation expands one wave at a time in the exterior algebra of the three determinants. For the two probes in [the direct calculation](primitive.py) the order-two wheel has row $(-38900736000,72576000)$. The four marked theta rows are $(7/3,7/120)$ times $1,2,1,1$. The first component plus 536 times the second gives zero and 168 respectively. Both choices of the marked endpoint give the same rows. The overall nonzero exceptional colour tensor is checked separately.
