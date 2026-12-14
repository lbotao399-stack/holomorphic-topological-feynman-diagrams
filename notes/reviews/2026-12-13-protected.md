# Protected normal brackets and two equivariant input maps

[Flavour action](../../explore/twisted-holography-N4/annular-handle/unmarked/protected.md) ·
[Higher pairs](../../explore/twisted-holography-N4/annular-handle/unmarked/higher.md) ·
[Independent checks](2026-12-13-protected.py) ·
[Receipt](2026-12-13-protected.json)

I recover the signed physical action, the flux lift and the obstruction
on the specified single-particle output. The first extension removes
the requirement of keeping one of the two higher inputs fixed, for
equivariant linear maps to bulk cohomology and an operation independent
of the choice of representatives.

## The current and its state

Use the [ordered superfield](../../sources/LLC_main.tex#L192),
$\eta_i=d\theta_i$ commuting, and the fundamental normalization
$\operatorname{Tr}(t_A t_B)=\tau\delta_{AB}$ with $\tau=1/2$.
The left derivatives of the superfield give twelve terms in its
normal differential, three scalar terms, six fermion terms and
three top-letter terms. In particular $-\theta_2\theta_3\beta_1$
contributes $(\theta_2\eta_3-\theta_3\eta_2)\beta_1$.
The odd input $J_A=\sum A_{ij}\operatorname{Tr}(\gamma^i\beta_j)/\tau$
cancels the negative inverse matter contraction. Differentiating
the second factor with respect to a fermion crosses the odd first
factor. Thus for traceless $A$,
$$
 \delta_A\gamma^k=\sum_i A_{ik}\gamma^i,\qquad
 \delta_A\beta_k=-\sum_j A_{kj}\beta_j.
$$
Both the constant and top letters have zero variation. On the
generating expression this is
$\sum A_{ij}(\theta_j\partial_{\theta_i}+\eta_j\partial_{\eta_i})$.
With ordered exterior coefficients and the commuting factorial
pairing, its adjoint on labels is
$\sum A_{ij}(\theta_i\partial_{\theta_j}+\eta_i\partial_{\eta_j})$.
This is also the action on the contraction generators of the
Koszul resolution. Indeed
$[e_j\wedge\iota_i,\iota_k]=-\delta_{jk}\iota_i$,
so the correction $-\sum A_{ij}e_j\wedge\iota_i$ cancels the
commutator of $V_A=-(Aw)\cdot\partial_w$ with $\sum_k w_k\iota_k$.

For the coefficient of $\operatorname{Tr}(\gamma^i\beta_j)$
in the quadratic generating form, the raw Gram entry against
the coefficient with indices $k,l$ is
$4(3\delta_{ik}\delta_{jl}-\delta_{ij}\delta_{kl})$.
Hence half of the raw coefficient contracted with $A$ gives
$6\tau J_A$, including the repeated commuting labels. This puts
the current among the genuine single gravitons.

For a second genuine graviton, the positive-order secondary
brackets vanish. At order $n>0$, the forest of ordinary vertices
with $s$ components allows at most $n-s+2s+1$ edges. Equality
with $2n+1$ forces singleton ordinary vertices and a direct edge.
Polarize the two exterior derivatives in any two normal directions.
One common covector annihilates both directions. Its three odd
differences on the direct edge and the two spokes to any singleton
are linearly dependent. Their exterior product vanishes. Tangent
jets do not act on these factors. This check uses the original
secondary bracket, with no auxiliary pairing.

On a commuting label $\eta^\alpha$ the corresponding Laurent
class is
$(-1)^{|\alpha|}\alpha!\,w^{-\alpha-1}$
times the tangent bivector. Acting by $-w_j\partial_{w_i}$
gives a new exponent $\alpha+e_i-e_j$, or zero in the Laurent
quotient if that exponent has a negative entry. For $i\ne j$ the
factorial ratio changes the coefficient $\alpha_i+1$ into
$\alpha_j$. For $i=j$ the extra one sums to $\operatorname{tr} A=0$.
This verifies the adjoint action directly on residues.

For the representative $U$ of the unit angular class,
$V_A+(A^T\bar w)\cdot\partial_{\bar w}$ preserves the radial
norm, barred Euler field and barred volume. Cartan's formula gives
$V_A U=-\bar\partial b_A$ with
$b_A=\iota_{(A^T\bar w)\cdot\partial_{\bar w}}U$.
Writing $P=\xi_{z_1}\xi_{z_2}$, the flux bracket with $V_A$
is $+\bar\partial b_A P$. Thus the lift is $V_A-Nb_A P$.
The second term brackets to zero with a normal Laurent state
because two tangent bivectors cannot survive one contraction.
Moving $\bar\partial$ past $l$ normal vectors gives the
boundary sign $(-1)^{l+1}$ in the [lift formula](../../explore/twisted-holography-N4/annular-handle/unmarked/protected.md#from-a-current-to-its-regular-symmetry).
In the primary output of rank $2+l$ and barred degree two,
the slot degrees including the dual test sum to at least
$1+(4+l)+(5-l)=10$. This excludes every positive order by
the [cyclic degree bound](../../explore/twisted-holography-N4/annular-handle/unmarked/README.md#degree-and-symmetry-hypotheses).

## Higher physical pairs and a second detector

Take $X=\gamma^1,\ Y=\gamma^2$,
$A_p=\operatorname{Tr}(X^p)$,
$B_q=\operatorname{Tr}(\beta_1Y^{q-1})$ for $p,q\ge2$.
The two terms at $\theta_2\eta_2^{q-1}\eta_3,\theta_3\eta_2^q$
give $qB_q,-qB_q$. Pairing against their signed difference
multiplies $B_q$ by $q((q-1)!+q!)=(q+1)q!$. The first
input is even, giving the negative contraction
$$
 \{A_p,B_q\}_{\mathcal I}=-p\tau
 \left(\operatorname{Tr}(X^{p-1}Y^{q-1})
 -\frac{\operatorname{Tr}(X^{p-1})\operatorname{Tr}(Y^{q-1})}{N}\right)
$$
for the traceless sector, with the center subtraction omitted
on unrestricted matrices. Each adjacent exchange in the first
trace is the variation of $-\beta_3$ in that slot. The gauge
terms cancel in the trace and two fan derivatives on this
primitive always overlap in $\theta_3$. Thus the averaged
ordering gives the same quantum class.

Here is a direct test in matrix units. Put $m=p+q-2$, take
$N\ge m$ and let $X=Y$ be the cyclic permutation matrix on the
first $m$ coordinates padded by zeros. This is a traceless
complex point of the complexified gauge representation. For
$1\le k<m$ the matrix $X^k$ has zero diagonal, and
$\operatorname{Tr}(E_{ij}X^k)$ on the cycle is one exactly when
$j=i+k$ modulo $m$. Thus the two first derivatives vanish
on the diagonal Lie subalgebra. Exactly $m$ ordered off-diagonal
pairs $E_{ij},E_{ji}$ contribute with inverse metric $\tau$.
The answer is $-p\tau m$. All shorter positive traces vanish,
as do classical boundaries because the odd superfield squares
to zero. A formal quantum boundary would have a classical boundary
at its constant term. For $q=2$ one has $B_2=\tau J_{E_{21}}$,
so reversing the current action reproduces the same sign.

## Direct test of the regular coefficient

To test the desired Laurent class use the dual holomorphic
monomial $w_1^{p-1}w_2^{q-1}$. Suppose the Laurent input is
$\partial_{w_1}^{p}U P/p!$. Integrating the final normal
divergence against the test transfers one derivative to the
monomial. For a regular vector component $h_i$ the resulting
residue, omitting the common $1/p!$, is
$$
 (-1)^{p+1}\partial_{w_1}^{p}
 \big(h_i\partial_{w_i}(w_1^{p-1}w_2^{q-1})\big)(0).
$$
It vanishes for $q\ge3$. At $q=2$ only the $w_1$ coefficient of
$h_2$ contributes. In the reversed arrangement the two terms of
the Laurent state of $B_q$ contain only $\partial_{w_2}$ and
$\partial_{w_3}$. They transfer the final derivative to $w_2$
or $w_3$ in the test, leaving $w_1^{p-1}$ intact. This proves
the higher vanishing independently of the explicit Laurent
multiplication formula. The degree argument uses one Laurent
input of degree at least four and the output test of degree five.
It applies to the indicated rooted cubic and all higher graphs
satisfying the homogeneous bound. Neither test assumes
equivariance of the chosen regular coefficient.

## Allowing both input maps to vary equivariantly

There is a stronger obstruction if the state maps respect the
normal $SL_3$ action. Keep the **same primary output**, of rank
two and barred degree two. Allow both input maps to be arbitrary
equivariant linear maps into the cohomology of
$$
 D=\bar\partial+t\Delta+N\{UP,-\}
$$
on the punctured fivefold, with nonnegative descendant powers and
the full polyvector fields.
Assume the rooted operation descends to these classes. For
$p\ge2,\ q\ge3$, this prescription still cannot give the
physical answer.

To prove this, denote the normal defining representation by $V$.
Use the two Dynkin labels $(a,b)$ of $SL_3$, so $V$ has labels
$(1,0)$ and $V^*$ has $(0,1)$. The scalar normal labels of
degree $p$ form $\operatorname{Sym}^p V$ of type $(p,0)$.
The labels with one exterior variable and commuting degree $q$
are closed exactly in the kernel of
$$
 V\otimes\operatorname{Sym}^q V\longrightarrow
 \operatorname{Sym}^{q+1}V
$$
under symmetric multiplication. The two summands have Young
diagrams $(q+1)$ and $(q,1)$, and the kernel has type $(q-1,1)$.
These are the label actions verified above. Passing to the image
of these modules under the single-trace construction or taking
finite-rank identities cannot supply a new type.

The primary component of barred degree zero is canonical on a
$D$-class. The differential has no term mapping into that component,
and its barred-degree-one primary equation makes the component
holomorphic. It extends across the removed plane by Hartogs.
The symmetry lift acts here by its regular part alone. The
normal Taylor coefficient of degree $d$ with $r$ normal vectors
lies in $\operatorname{Sym}^d V^*\otimes\Lambda^r V$, with
tangent data in trivial normal representations. The decompositions
are

| $r$ | Types, omitting negative labels |
|---|---|
| 0 or 3 | $(0,d)$ |
| 1 | $(1,d), (0,d-1)$ |
| 2 | $(0,d+1), (1,d-1)$ |

For $r=1$ take contraction and its traceless kernel. For $r=2$
use $\Lambda^2 V=V^*$ and split off symmetric multiplication.
Every first Dynkin label is at most one. Neither $(p,0)$ nor
$(q-1,1)$ can occur, so the primary holomorphic component
of each input is zero. This uses equivariance on cohomology
only. It does not require a particular equivariant section to
representatives.

The primary barred-degree-one component of either lift is now
$\bar\partial$-closed and can be removed by subtracting a
$D$-boundary. Indeed the polyvector bundles are trivial and
$H^1(\mathbb C^2\times(\mathbb C^3\setminus0),\mathcal O)=0$.
In the three-chart cover $w_i\ne0$, a Laurent monomial with
negative exponents on a proper subset occurs in intersections
containing that subset. Its complex contracts by adding any one
of the other charts. Monomials negative on all three coordinates
first occur in degree two. The Laurent splittings converge on
compact subdomains, and the chart intersections are Stein.
The primitive uses the same polyvector rank as the degree-one
component. Higher flux corrections are taken in the full complex.

The resulting two representatives both have degree at least two
since every positive descendant contributes at least two. At
positive order the required degree is at least $2+2+5=9$ with
the output test, while at most eight is available. At zero order
a connected graph of three physical slots is the primary cubic.
The two primary inputs already carry at least four barred degrees,
which cannot yield an output of barred degree two. Thus the selected
channel vanishes. At $q=2$ the second input is of type $(1,1)$,
precisely the regular linear symmetry allowed by the table.

This argument constrains operations descending to the stated
cohomology. For a representative-dependent rule it gives the
vanishing on the representatives just constructed. It does not
exclude new contacts on the missing plane, a nonlinear dictionary
or a different output operation.

## Consequence for the full formal complex

A stronger conclusion follows with the full formal polyvector
algebra on the puncture. Use formal series in **nonnegative**
powers of $t$, with differential $D$ as above and $SL_3$ action
on cohomology given by the lifts $\widehat V_A$. The lifts
satisfy the Lie relations on cohomology by their Cartan boundary.
The following statement uses multiplication in the full algebra.
The free minimal slot bound $r+k\le4$ by itself would not justify
that step.

Suppose the two input maps and the bilinear operation on
cohomology are equivariant. Require the primary output to come
from the ordinary rooted cyclic operation, so a primary output
of rank $r$ and barred degree $b$ is obtained from a cyclic test
of rank $4-r$ and barred degree $5-b$ before the last divergence.
At order zero use the classical primary cubic. At positive orders
use the homogeneous degree and simultaneous odd-contraction
identities of the [unmarked class](../../explore/twisted-holography-N4/annular-handle/unmarked/README.md#degree-and-symmetry-hypotheses).
Descendant outputs can be arbitrary subject to the stated descent
to $D$-cohomology.

**Claim.** The entire output class vanishes on any pair of normal
single-graviton summands having first Dynkin label at least two.
These include $A_p,B_q$ for $p\ge2,\ q\ge3$.

1. In commuting degree $p$ the three normal pieces, in order of
   exterior degrees zero, one and two, have types
   $(p,0),(p-1,1),(p-1,0)$. For the last identification use
   $d(\theta_1\theta_2\theta_3\operatorname{Sym}^{p-1}V)$.
   The differential is injective there, and its image is the
   whole kernel by the Euler homotopy. Every input in the claim
   therefore admits the representatives constructed above.
2. For either normalized input its barred degree plus twice its
   descendant level is at least two. To obtain a primary output
   with $b\le2$ the test contributes barred degree at least three.
   At positive order the total physical polyvector rank in the
   three slots is therefore at most $8-2-2-3=1$. At least two
   of the three normal odd generators are absent from each
   monomial across the three slots. Wedge one missing generator
   into the test slot and apply its simultaneous contraction.
   Only the original monomial remains. This proves zero. At zero
   order the two primary barred degrees sum to at least four.
   Thus all primary components of barred degrees zero through
   two vanish, independently of the output rank. Rank five is
   already absent after a final divergence on a fivefold.
3. Let $Y$ be the resulting closed output. Its primary components
   of barred degrees three through five can be removed successively
   by $D$-boundaries. In fact the lowest nonzero barred degree at
   $t^0$ is $\bar\partial$-closed, and Dolbeault cohomology above
   degree two vanishes by the same three-chart cover. Subtracting
   $D$ of a Dolbeault primitive changes no lower degree because
   the flux raises barred degree by two. This gives
   $[Y]=[tZ]$ for a closed $Z$, since multiplication by $t$
   on the field complex is injective.
4. Every such class is invariant. The lift $\widehat V_A$ is
   odd and closed. The second-order product rule in the convention
   $\{V,f\}=V(f)$ gives
   $$
   D(\widehat V_A Z)=t\{\widehat V_A,Z\}
                    =\{\widehat V_A,tZ\}.
   $$
   Indeed $\bar\partial$ and the flux bracket are derivations.
   The cross term of $\Delta$ has the displayed positive sign
   for an odd first factor. Thus the operation takes values in
   the trivial representation.
5. The dual of $(a,b)$ has labels $(b,a)$. Each allowed input
   has $a\ge2$ and $b\le1$, so no two allowed input types are
   dual. Their tensor product has no trivial quotient. Equivariance
   forces the claimed zero.

This gives a contradiction to the nonzero physical detector in
the full formal setting even before choosing a linear output
dictionary. It concerns the specified **bilinear** operation on
unmarked states. It does not rule out the action of marked
sources, or operations defined only with chosen representatives
and additional contacts.

## Replay

The [code](2026-12-13-protected.py) checks the normal action,
raw quadratic Gram matrix, 23,368 Laurent transformations,
169 character identities through degree 24 by alternating
determinants, 1,058 cyclic-matrix tests and 2,209 dual residues.
Through degree 24 all 4,489 ordered pairs of the 67 indicated
summands have zero trivial multiplicity. The positive-order degree
bound leaves 28 choices of input degrees and output test for barred
degree at most two. All have total polyvector rank at most one.

~~~sh
python3 -B 2026-12-13-protected.py | cmp - 2026-12-13-protected.json
~~~
