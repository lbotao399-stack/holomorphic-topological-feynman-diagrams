# The independent fifth input and its old vector variation

Here is a homogeneous comparison for the coupled system. It
includes the **fourth** assignment reached by a vector cut
from the fifth input. The pure output is the corrected
thirteen-current projection. The comparison holds with the
full high error in the old spinor equation. It imposes no
evaluation-kernel condition on the fifth input.

Use [the differentiated system](coupled.md) and
[the ordered operators](jacobi-triple.md). At the old orders
twelve, eleven and ten take the differences $\ell,k,u$ of the
pure, full two-spinor and shifted four-spinor coefficients.
Fix all earlier sources and take these differences starting at
five vectors. At five they have respectively $23,19,15$ skew
letters, with the last count effective. Let $\chi$ be high in
the sense of the ordered operators. Assume through six
$$
 d\ell+B k=0,\qquad d_S k+gu=\chi,\qquad
       \mathbb D u=0 .
 \tag{1}
$$
Take $\chi=0$ at seven. Denote the old three residuals at seven
by $P_7,E_7,D_7$, taking the second in the quotient by high
terms. An arbitrary seventh extension of $\ell,k,u$ suffices.
This is the homogeneous part of (2) in the differentiated
system. At higher order we keep only the contacts on these
three inputs. An additional $L_2$ contributes the boundary
$(\pi B L_2,d_S L_2)$, and the $Q$ terms are removed as in
(8a) there. Write $\pi=\pi_{13}$.

The following calculation takes **all** placements induced
by a chosen fifth input. It proves that its corrected
ambient pair (9) there, with the old primitive specified
below, is a total boundary through five. In particular its
pure class after removing the spinor component is zero.
This does not remove an independent change of the old
seventh transport primitive by a nonexact closed current.
The inhomogeneous forcing of (10) there is separate.

## One additional old gauge degree

Use $J_o,Z_o$ for the old operators, with outputs in the
ambient spinor quotient of threshold seventeen and the
eleven-current projection. Write $J,Z$ for the new operators
on the augmented input of [the high comparison](jacobi-triple.md#the-extra-high-term).
On four-spinor entries alone the second argument of $J,Z$
is zero. Use the [low meromorphic enlargement](../four-spin/output-maps.md#a-low-meromorphic-comparison)
on both sides.

Extend the old operators so that
$$
             \partial J_o=G,\qquad
             \partial Z_o=\pi_{11} B J_o
$$
on gauge cycles of effective degree fifteen and all cochains
of degrees fourteen and thirteen. For each input in order
the spinor gauge degrees used and the only possible pure
transport obstruction are
$$
 \begin{array}{c|c|c}
 15&20,19,18,17&2\\
 14&19,18,17&1\\
 13&18,17&0
 \end{array} .
$$
Indeed the [old gauge groups](../four-spin/twelve-low.md#the-three-vector-two-spinor-term)
vanish throughout this range. On the pure side the sole
gauge degree is twenty-two, compared with $q+9$ on the
right side for effective input degree $q$. The
[rank-four point argument](../marked-scaling.md#point-assertion)
has determinant gain two and injective restriction through
vector degree two. The input translation splitting and
extension to cochains by the already solved values on
gauge cycles are as in the [new construction](jacobi-triple.md#one-more-ambient-gauge-degree).
Choose this extension for the old operators from the start.
Only their displayed identities and ranges are used below.

Mark one old vector by the independent odd vector of
[the lowering comparison](inflow.md#one-independent-old-vector).
Write $a$ for the odd operation replacing this mark by the
prescribed two-current vector, and $\tilde a$ for its
shifted version. The old operators act with the mark a
spectator. Extend the operator $N$ there by one order in
each direction, and solve for another even operator $M$:
$$
 \begin{aligned}
 \partial N&=aJ_o-J\tilde a,\\
 \partial M&=Z\tilde a-aZ_o-\pi B N .
 \end{aligned}                                                     \tag{2}
$$
The right sides are closed by the disjoint cuts,
$\partial a=0$ and the indicated operator equations.
For $q=15,14,13$ as above the counts are now
$$
 \begin{array}{c|c|c}
 15&23,22,21&1\\
 14&22,21&0\\
 13&21&\text{absent}
 \end{array} .
$$
In fact the first right side has spinor degree $q+8$.
The second has pure degree $q+12$ and determinant gain
three with a single old vector, giving base weight at
least twenty. This proves (2) by the same procedure. Only
$M_0$ at fifteen can have nonzero output. In particular
the second line at fourteen is precisely the zero-vector
identity (8) of the differentiated system.

For a field $u$ with old vectors let $r u$ replace one
of those vectors by the mark, summed over the slots. Use
$\mathsf N=Nr$ and $\mathsf M=Mr$. With $A$ the lowering
tree and $\widetilde A_0$ its shifted version, let
$A_{\rm site}$ cut just an explicit vector of an operator.
The subscript on $\widetilde A_0$ here means two pure
metric currents. Write $D_V$ for the variation of the
transport on the nonvector slots by the marked vector,
including its value and prolongation. Then
$$
 \begin{aligned}
 \partial\mathsf N&=A J_o-J\widetilde A_0
                      -A_{\rm site}J_o-N D_V,\\
 \partial\mathsf M&=Z\widetilde A_0-A Z_o-\pi B\mathsf N
                      +A_{\rm site}Z_o-M D_V .
 \end{aligned}                                                     \tag{3}
$$
Indeed $r$ has degree zero and $\partial r=-D_V$ by taking
the coefficient of the independent mark in the ghost law
for the base plus its [difference](../four-spin/vector-flags.md#independent-coefficients).
The removed old-vector operation is precisely the linearized
action on the mark. Differentiating an explicit site of an
operator gives the $A_{\rm site}$ term. These formulas apply
before transferring derivatives off the old vectors.

## The old equations as a complex

In this calculation use the even list of inputs
$z=(\ell,k,u,\chi)$ with the last position shifted so that
in the fifth row it has twenty skew letters. Give the list
the differential
$$
 \mathcal D z=
    (d\ell+B k,\ d_S k+gu-\chi,\ \mathbb D u,\ -d_S\chi+xu),
       \qquad x=d_Sg+g\mathbb D .                                \tag{4}
$$
This is a complex on cochains. The off-diagonal terms in
its square vanish by $Bg=B\chi=0$, the definition of $x$,
and $d_S x=x\mathbb D$. All grades of $k$ are retained.
Adjoin an old ambient spinor $w$ and a pure eleven-current
cochain $m$ with differential entries
$$
       k+J_o u-d_S w,\qquad
       \pi_{11}\ell-Z_o u-\pi_{11}B w-dm .                        \tag{5}
$$
Here $k$ in (5) is projected to the old ambient quotient.
The two squares vanish by the old operator equations,
since $g$ gives $G$ in this quotient. We use (4),(5)
only where the operator equations have been constructed.
In particular in the top gauge degree the four-spinor
input is a gauge cycle. Denote the combined differential
again by $\mathcal D$.

For a fifth input satisfying (1), choose $w$ through six
to solve the first equation of (5) with zero right residual.
Indeed $k+J_o u$ is closed through six and the gauge degrees
are nineteen and eighteen. Its residual $U_7$ in (5) at seven
obeys $d_g^S U_7=E_7+(J_o)_0 D_7$. The second entry of (5)
is then closed through six. At five its gauge degree is
twenty-three and there is no cohomology. Choose $m$ there
to remove it, and let $\lambda_6$ be the remaining sixth
entry. It is a gauge cycle in degree twenty-two, hence an
expression in eleven closed currents. At seven there is no
pure cochain with eleven metric factors in degree twenty-one.
Differentiating the second entry of (5) gives
$$
        d_X\lambda_6=\pi_{11}(P_7-B_0U_7)-(Z_o)_0 D_7 .
 \tag{6}
$$
Thus the old primitive $M_6$ can be taken to be $\lambda_6$.
A change of $w,m$ may instead be made by their full boundaries
through the indicated counts. Equation (6) never sets an
arbitrary closed change of $M_6$ to zero.

## The contact operator on (4)

Use $P_1^0=P_1(-,0)$, $P_2^S=P_2(0,-)$,
$S=S_1(0,-)$ and $c,\theta$ from the ordered calculation.
The new operator on (4) has entries
$$
 \begin{aligned}
 p&=P_1^0\ell+P_2^S k+c u,\\
 e&=\beta\ell+S k+\theta u,\\
 v&=(\widehat\beta k+\widetilde A u,\chi).
 \end{aligned}                                                     \tag{7}
$$
Unlike $\widetilde A_0$, $\widetilde A$ uses **all** first
trees with pure leaves. In the third component use
$\mathbb D_V,\mathcal G$ of the [augmented calculation](jacobi-triple.md#the-extra-high-term).
As operators of odd degree with input differential
$\mathcal D$ these satisfy
$$
       \partial p+B e=P u,\qquad
       \partial e+\mathcal G v=E u,\qquad
       \partial v=V u .                                         \tag{8}
$$
On the right $P,E,V$ are the even operators of that
calculation. For example the extra terms from the second
entry of (4) in $\partial p$ are $P_2^S gu-P_2^S\chi$.
The second term vanishes. In $\partial e$ the corresponding
terms are $Sgu-S\chi$ and $S\chi$ is restored by
$\mathcal G v$. In $\partial v$ the terms $-\widehat\beta\chi$
and $\widehat\beta\chi$ likewise cancel. This proves (8)
using the two first identities on a full spin input. It
is important here that (4) uses the full $g$.

Give a new pair the differential
$$
           \delta(p',e')=(dp'+\pi B e',d_S e') .
$$
With $Y,R$ as in the [ordered comparison](jacobi-triple.md#the-ordered-source-comparison)
form the two odd operators
$$
 \begin{aligned}
 \Psi&=(\pi p-Zv-Ru,\ e+Jv-Yu),\\
 \Psi^\sharp&=\Psi+\delta\alpha-\alpha\mathcal D,\qquad
       \alpha=(A m+\mathsf M u,\ A w+\mathsf N u).
 \end{aligned}                                                     \tag{9}
$$
Here $\alpha$ is even. By (8) and the four homotopy
equations, $\delta\Psi+\Psi\mathcal D=0$. Thus
$\delta\Psi^\sharp+\Psi^\sharp\mathcal D=0$ as well.
Only the zero- and one-vector equations on point gauge
cycles at five are needed. For clarity the terms of $v$
without a lowering have effective degree eighteen at five.
The single lowering in $v$ on such a cycle uses degree
nineteen and is a gauge cycle. Its transports through
two sites are allowed. An input of degree fourteen
produced by a second site in (4) can only enter the one-site
equation by a lowering. Its image then has degree eighteen.
Equivalently, the change by a lowering acts on the old
stronger equation before dropping the lower sites. In (9)
the $Y,R$ terms never lower and use degree fifteen on
cycles and fourteen on cochains. The $q=13$ construction
in (2) is used on the seventh coefficient of $u$.

The relevance of the added boundary is that $\Psi^\sharp$
has no vector lowering on **any** of these inputs. In
$\delta\alpha-\alpha\mathcal D$ its second component is
$$
 -A k-J\widetilde A_0u+
       \{d_S,A\}w-A_{\rm site}J_o u-ND_Vu .
$$
The first component is
$$
 -A\pi_{11}\ell+Z\widetilde A_0u+
     \{d,A\}m+\pi A_{\rm site}B w+A_{\rm site}Z_o u-MD_Vu .
$$
These are expansions of (3),(5), using
$AB+BA=A_{\rm site}B$. The two anticommutators here
are the prolonged action of the negative two-current
vector on nonvector slots and zero on old vectors.
Thus the negative changes cancel exactly in (9).
The trees at changes one and three are kept.

The zero-change part now acts on unflagged point
coefficients, leaving every vector spectator intact.
In checking the one-vector identity at a point one may
start with no old vector. Terms cutting an old vector
at positive change can act on the input differential
only from change two. These observations, together
with the [grounded test](../four-spin/output-maps.md#passing-to-point-actions),
give the point gauge and one-vector identities. The
prolonged variations include the value of the substituted
vector. Constant external translations cancel by translation
linearity. This is where the independent variation in (2)
is required.

On the actual homogeneous tail, $\alpha\mathcal D$ through
six has pure term $A\lambda_6$ and spinor term
$A U_7+N_0 rD_7$. Indeed $M$ vanishes on degree fourteen.
Consequently (9) is the pair [corrected for the old inflow](coupled.md#removal-of-the-fifth-input)
plus the total boundary $\delta\alpha$. This accounts
for the fourth assignment and its further derivatives
without a gauge inverse on saturated metric coefficients.

## Point image at five

Take gauge cycles of (4),(5) on the point coefficients
with skew degrees
$$
  (\ell,k,u,\chi,w,m)=(23,19,15,20,18,22).
$$
Let $(p_0,e_0)$ be the zero-change part of $\Psi^\sharp$
on such a cycle. Then
$$
     d_g^S e_0=0,\qquad d_g p_0=-\pi B_0 e_0 .
$$
Choose $d_g^S b_0=e_0$ by the new ambient vanishing at
twenty-two and take
$$
                     I=p_0-\pi B_0 b_0 .
 \tag{10}
$$
The result is independent of the choice since the gauge
group at twenty-one is zero and a pure gauge boundary
here would start in degree twenty-five. It lies in the
gauge cycles of degree twenty-six on thirteen metric
factors, precisely the closed two-form currents.

For an old gauge cycle $z$ let $z'$ be the one-site term
of its differential $\mathcal D$, including (5). It is
again a gauge cycle by the square identity. On point
symbols the two one-site equations read
$$
 \begin{aligned}
 d_X p_0+\pi B_1e_0+\pi B_0 e_1+p_0(z')&=0,\\
 d_X^S e_0+d_g^S e_1+e_0(z')&=0 .
 \end{aligned}
$$
The pure one-site term vanishes by skew count. Use
$b_0(z')=d_X^S b_0-e_1$ and
$d_X B_0+B_0d_X^S=-d_g B_1-B_1 d_g^S$ on the primitive.
One obtains $d_X I+I(z')=0$, with the odd operator sign.
In particular the map intertwines positive vector fields
with the full old action on the gauge cycles.

It factors through the cycles of (4) alone. To see this,
let the first four inputs vanish. Then $d_g^S w=0$,
$d_g m=-\pi_{11}B_0w$. At the old ambient gauge degree
eighteen write $w=d_g^S y$. Consequently
$m=\pi_{11}B_0y+z_0$ with $z_0$ an eleven-current gauge
cycle. The zero-change expressions from (9) are
$$
         e_0=\{d_S,A\}w,\qquad
         p_0=\{d,A\}m+\pi A_{\rm site}B_1 w .
$$
The commutator on $z_0$ is zero since the two-current
vector preserves the closed two-form by alternation.
Use $b_0=\{d_S,A\}y$. The identity
$$
      \partial(AB+BA)=\{d,A\}B-B\{d_S,A\}
$$
on $y$ has zero projected gauge boundary on the left
by degree twenty-five. Its other term is
$-\pi A_{\rm site} B_1 d_g^S y$. This proves $I=0$ on
the stated kernel. Conversely any cycle of (4) lifts
to one of (5) by the gauge arguments for $w,m$ before
(6). This establishes the factorization without any
equivariance assumption on the choices of these primitives.

## Translation splitting and vanishing

On gauge cycles of (4), $\chi$ is determined. Keep the
ordinary ambient cochains $(\ell,k,u)$ with $k$ **full**,
requiring
$$
 d_g\ell+B_0 k=0,\qquad
 d_g^S k+g_0u=0\pmod{\text{high}},\qquad
 \mathbb D_g u=0 .
$$
There are triangular auxiliary projective operators on
these cycles. Take half-density spinors on the diagonal
and the one-site maps $B_1,g_1$ from $k,u$ respectively
above the diagonal. Here the subscript $1$ uses the same
projective test as the diagonal. The [point identity](../spin-ten/endpoint.md#the-image-at-a-point)
works for a scalar test with arbitrary momentum and the
auxiliary fields, also on the two paired spinors by
[the contact comparison](../four-spin/constrained.md#contact-and-the-extra-tree).
The two adjacent identities and $B_0g_1+B_1g_0=0$ prove
preservation of the three requirements. The auxiliary
action is used only for this splitting.

Filter the ambient direct sum by first retaining $\ell$,
then $\ell,k$, then all three. The projective operators,
translations and cycle conditions are triangular for
this filtration. Count derivative degree relative to
each old exponent $n$ by subtracting $5n$, so each
off-diagonal projective action has degree minus one.
At positive translation Koszul degree the anticommutator
with exterior multiplication by the projective operators
is triangular with invertible diagonal by the
[projective estimate](../four-spin/triple.md#the-two-transport-images-before-projection).
Indeed every diagonal has at least fifteen skew jets.
Its inverse on any bounded weight space is a polynomial
in the anticommutator. Thus it restricts to all invariant
subspaces and passes to invariant quotients. No commutation
of two triangular projective operators is needed. This
proves freeness over translations and injectivity on
integration for the gauge cycles, the ambient quotient
by these cycles and the successive filtered terms.
One can work first in fixed finite pole and jet bounds
as in the ordered calculation.

Apply this same filtration to the map $I$. At each step
where its restriction to the preceding space has been
proved zero, the new input is a subquotient with the
ordinary positive-field action on $\ell,k$ or $u$. Filter
its free translation generators by derivative degree.
Nonlinear fields send a generator to translates of lower
ones. The spatial slots of each dual generator are upper,
and the respective determinant gains are $1,2,3$.
Consequently the [degree-zero rank-four contraction](../marked-scaling.md#point-assertion)
has base weight at least ten. There is no equivariant
map into thirteen closed two-form jets on any such
graded input. Thus
$$
                            I=0 .
$$
This is a point cochain equality. For integrated fifth
inputs lift the gauge cycles before taking coinvariants,
using the translation splitting just proved. The choices
of $w,m$ can be made on the lifts. A difference in the
integrated choices gives zero by the same kernel argument
after (10), using the split spinor comparison and the
closed current calculation with spectators.

Finally $\Psi^\sharp$ starts at five on these inputs.
Its fifth component is exactly
$(\pi B_0 b_0,d_g^S b_0)$ by (10), a total boundary.
Undoing the change in (9) proves the claim through five
on the homogeneous tail. In particular this statement
uses the old correction of (6) and all new sixth tests.
It concerns the **ambient** corrected class. A comparison
of the inhomogeneous source and of the actual evaluation
kernels is still needed for the physical equation.

The [replay](tail.py) checks the operator signs, the
three gauge ranges and the dependence on the choices in
(5).

~~~sh
python3 -IB tail.py | cmp - tail.log
~~~
