# The remaining four-spinor source and the marks at nine vectors

Use the [free six-vector representative](six-free.md) and the
[paired lift on the higher coefficients](six-free.md#paired-lift-on-the-new-representatives).
In this calculation $Z$ denotes $Z'_9$, the nine-vector term with
its pure metric replacement already subtracted. Use $Z^{(1)}$ for
its one-slot spin metric completion. Let $C$ be the formal paired
representative of $C'_{\ge8}$, including its possible correction
at seven in the evaluation kernel. Write $G$ for the four-to-two
hexagon, with $G_{\rm pair}$ denoting the paired convention on $C$,
$B$ for the two-to-zero hexagon, and $T_\ell$ for the first loop.
The part to treat through nine vectors is
$$
       S_{\rm high}=G_{\rm pair}(C)+T_\ell^{[2]}(0,Z)+G(Z^{(1)}).
$$
There is a two-spinor cochain $J$ of degree twenty-four such that
through nine vectors
$$
       S_{\rm high}=d_S J+Q_*,\qquad [\pi_9 B J]=0 .               \tag{1}
$$
Here $\pi_9$ selects nine cyclic Lie-degree-two factors. Use
$f=m-l$ and $L=2a+m+l$ for $a$ cycles, Clifford degree $2m$ and
relative spinor order $l$. The remainder is in $f\ge7$, $L<13$,
cyclic Lie degrees at least four and, at exactly $L=13$, open
Lie degrees at least three as in the [pure reduction](nine-spin.md#pure-input).
It has zero projected contact through nine.

## A finite quotient before the paired contact

Keep four ordered spinors in the pairing $(12),(34)$. Take the
sum $N$ of the **two** Clifford degrees. Let $u$ be the total
polynomial order on the two momentum differences within the
pairs, keeping the pair sums fixed. Quotient out
$$
                              N-2u\ge22 .                         \tag{2}
$$
Use the filtration by upper bounds on $u$ at fixed $N$. Total
momentum elimination preserves it. Indeed after integrating off
the first spinor use momentum $r_2$ on the second, the sum
$r_3+r_4$ on the other pair and momentum $r_4$ on the fourth.
The transverse order counts $r_2,r_4$ at fixed $r_3+r_4$.
This differs from the differences convention by invertible
rescalings and additions of terms independent of these two momenta.
The same argument permits either pair exchange or a transposition
within a pair, including its formal adjoint on coefficient jets.

The quotient is stable under the abelian-spinor differential.
Splitting skew jets changes neither count. A Taylor insertion
on the spinor arguments can remove at most two ends. If it uses
no transverse derivative, the two spin actions within a pair
combine to their commutator action on one Clifford matrix, which
preserves its exterior degree. Otherwise $u$ decreases by at
least one. In vector transport a transverse derivative can restore
at most its one momentum in the vector pairing. When only the pair
sum is differentiated that pairing uses the sum itself. Constant
transport drops out by zero divergence. This is also the
[local momentum filtration](source-grade.md#a-filtration-on-the-full-stalk)
in the paired coordinates.

Project to even Clifford degree on each pair as in the
[residue calculation](source-poles.md#moving-the-pole-at-infinity).
An odd degree on the contracted pair has zero scalar trace against
skew actions. Then take skew symmetry within each pair and symmetry
under exchange of pairs after taking ordered expressions, with full
formal adjoints. Denote this projection by $P_{\rm pair}$. Then
$G_{\rm pair}P_{\rm pair}$ sends (2) to $f\ge7$. The contracted pair
can use at most ten ends. The remaining degree is at least $12+2u$
and its order at most $u$, because the total momentum of each
pair may be transferred. Thus $m-l\ge6$. At equality the leading
term vanishes by negative transpose, since the retained parity is
odd. This argument applies to free coefficient jets, with arbitrary
additional transports in the hexagon.

## The paired equations hold before taking the loop

Take ordered lifts $C_7,C_8,C_9$ from the
[finite-pole residue](source-poles.md#moving-the-pole-at-infinity)
of the paired preimage. We use their **classes in the quotient by**
(2). Let $\widehat A(Z)$ be the corresponding finite-pole residue
for the [explicit bracket variation](source-poles.md#killing-the-jacobi-principal-parts)
$A(Z)=(\beta-\beta_D)Z$. Here $\beta_D$ varies the metric arguments.
With $d_g$ the abelian-spinor gauge differential and $\nabla$ the
point transport after integrating off the first spinor, the equations
are
$$
 \begin{aligned}
   d_g C_7&=0,\\
   \nabla C_7+d_g C_8&=0,\\
   \nabla C_8+d_g C_9&=-\widehat A(Z),\qquad d_g\widehat A(Z)=0 .
 \end{aligned}                                                       \tag{3}
$$
To see this apply the finite-pole residue to the principal part
equation for $B_U$ in the lifted simultaneous solution. It commutes
with splitting, spin action and transport before evaluation. The
remaining term is the residue of $\operatorname{pp}Y_U$. For a
term with $p$ paths and local parameter order $j$ the
[infinity formula](source-grade.md#the-remaining-residue) gives
$$
           N=2(17-p+j),\qquad p-j+u\le6,\qquad N-2u\ge22 .
$$
The gauge error on $\widehat A$ is similarly the residue from $Y_A$,
with $p\le5$ and $u=0$. The same bound works in the gauge equation
with the coefficient of each $Z$ mark held independent. These
arguments use only finitely many exterior degrees at every fixed
jet order. In particular no inversion of an evaluated colour
relation occurs in (3). On the source use the
[comparison of contractions](source-poles.md#comparing-the-source-contractions)
$$
                   G_{\rm pair}P_{\rm pair}\widehat A(Z)
                                 =G(A(Z))\pmod{f\ge7}.             \tag{4}
$$
Its calculation allows independent intact words and current jets,
since the two tests use the explicit cut count and the absolute
order on the differentiated pair, without their transport equations.

## Independent operators

For each $C_i$ use an independent scalar-output point operator on
its skew arguments and on the three spinors remaining after the
integration by parts. Pair with the undifferentiated first spinor.
Take the ordered coefficient in the quotient by (2), imposing
$\ker d_g$ at seven. The map $d_g$ on operators means the positive
gauge map on all argument slots, with its total sign and with no
gauge field left in the operator coefficients. This map is pointwise
because the first spinor is undifferentiated. It intertwines vector
transport. Choose linear-equivariant representatives before applying
$P_{\rm pair}$ at the integrated level. This order of operations
allows the exchanges to differentiate the operator coefficients.
Expression (2) ensures that the resulting contact in the quotient
is independent of any choices.

For $Z$ take an independent scalar-output coefficient on the
exterior paths and closed current arguments, with their original
symmetries and derivative orders. Keep the colour tensors of the
paths fixed. With $b,c$ triples and quintuples and $s,r$ two- and
four-form counts the full list at nine is
$$
 \begin{array}{c|l}
  (b,c)&(s,r)\\\hline
  (1,0)&(4,0),(2,1),(0,2)\\
  (0,1)&(3,0),(1,1)\\
  (3,0)&(1,0)\\
  (2,1)&(0,0)
 \end{array}
$$
Indeed $3b+5c+2s+4r=11$, $b+c$ odd and $c\le1$.
The assignment $Z\mapsto\widehat A(Z)$ is natural under transport.
Varying an explicit letter uses $\partial Q$, and varying a fourth
trace uses an exterior derivative of a whole pairing. The residue
and colour projections act only on the internal indices. Thus
after expressing the result as a point operator, derivatives on the
independent coefficients are retained by the ordinary product rule.
Use finite jet-order bounds containing the given inputs, enlarged
on earlier rows to contain the following right sides.

Give the fields assigned vector counts as indicated by their
subscripts and use the additional operator equations
$$
    \nabla C_7=-d_g C_8,\qquad
    \nabla C_8=-d_g C_9-\widehat A(Z),\qquad
    \nabla C_9=\nabla Z=0 .                                      \tag{5}
$$
This defines a differential. In fact $d_g^2=0$ and
$d_g\widehat A(Z)=0$ in the quotient, so the right hand side on
$C_7$ has the required target and its additional differential
vanishes. On $C_8$ use naturality and the two zero assignments.
There is no assertion that the actual $Z'_9$ is homogeneous.
Its true equation may involve the pure term at ten vectors.
By (3), substitution into any expression linear in these fields
commutes with the differential through **nine** vectors. A
discrepancy on the two last fields begins at ten, also after
spatial derivatives. The outgoing test at ten below is performed
on the independent fields.

## The two contact identities on the operators

In this auxiliary calculation use the same $S_{\rm high}$ with
$G_{\rm pair}P_{\rm pair}$ on the three independent paired fields.
Divide out $f\ge7$, $L<13$, cyclic Lie degrees at least four,
the singleton-free representatives above thirteen and, at
exactly thirteen, open Lie degrees at least three. The latter
subcomplex uses the [symbol projection](nine-spin.md#pure-input).
Then
$$
               d_S S_{\rm high}=0\ \text{in this quotient},\qquad
               \pi_9 B S_{\rm high}=0 .                           \tag{6}
$$

First apply the [paired differential identity](jacobi.md#an-arbitrary-four-spinor-input)
to (5). By (4) the contribution is $G(A(Z))$. The metric
completion contributes $G(\beta_D Z)$, using its full Hessian and
$Z$ with ordinary operator transport. The differentiated first-loop
identity on $Z$ contributes the negative of their sum, the bracket
variation $-\beta(BZ)$ of its pure loop, and the tree on the
coefficient transport vector. This uses the
[Jacobi test in the high-grade quotient](jacobi.md#contraction-with-the-jacobi-tensor),
valid for the three-path marks as well.

The pure loop has at most $s+r+\lfloor(b+c+5)/2\rfloor\le7$ cycles.
At equality it is a single triple with four old currents and five
gauge actions. The [circle calculation](README.md#the-first-spinor-loop)
pairs that triple with a first jet, giving a fourth trace with
six two-forms. Its bracket retains that trace or gives the exterior
triple with six currents at $L=13$. With fewer cycles the bracket
has $L\le11$. The additional tree replaces the transport vector
on the operator by the prescribed vector substitution. It keeps
the original paths and adds at most two metric factors. After
transferring derivatives off the operator variation, the tensor
action is the Lie derivative on the entire output and the input
actions. On the exterior columns this uses just their Jacobian
action at the point. The resulting scalar transport of the
integrand is a divergence. Thus terms without a fourth trace have
$L\le 2s+4+b+c\le13$, with equality only on a triple with six
two-forms. This proves the first assertion of (6).

For the second assertion the paired and metric contractions have
zero composite by exchanging the two internal spin pairs. For
$T_\ell^{[2]}$ use the [second derivative identity](../second-contact.md)
on $Z$ with coefficients held fixed. A pure theta with a single
path has at most $s+4\le8$ cycles for a path cut or a bivalent
mark. A current cut gives at most $s+r-1+3$. For three paths
the bivalent and current bounds are $s+5$ and $s+5$. A skew cut
on a path of length $p$ gives at most
$s+\lfloor(2+p-1+8)/2\rfloor\le7$ by the
[direct count](ten-pure.md#direct-contact). These inequalities
also hold on the differential with coefficients fixed, since
transport preserves the path and current slots. The other part
of the composition is the first pure derivative on $BZ$. Its
skew loop reaches at most eight cycles and its tree at seven
input cycles retains the fourth trace. This proves (6) with the
coefficient momenta unrestricted.

## Primitive and projected image

Use the [two comparisons](ten-spin.md#the-two-comparisons) at
$L=13$ and above it. For completeness the high-part obstruction
on ordered operators is in degree twenty-six. On the gauge page
the skew count is $q=24-h\le17$. With $x$ singletons,
$m=x+b+c$, $x\le5$, the inequality $m-l\ge7$ implies $b+c\ge2$.
Hence
$$
                   L\le q+x-b-3c-7\le q-4\le13 .
$$
At equality use the [full contraction at thirteen](nine-spin.md#the-whole-last-level)
in the smaller quotient. Above thirteen the quotient
by the singleton-free representatives is acyclic by the momentum
contraction, with no obstruction from the high part. Filter first
by the assigned fields in (5), so these comparisons apply with
ordinary transported coefficients. Consequently (6) admits a
primitive modulo the indicated subspaces through ten vectors.

Lift the primitive, then project to negative formal transpose.
Above thirteen there are no surviving singleton-free representatives
in the remainder, since $q=23-h\le16$, $L$ is odd and the first
odd path requires $q\ge L+2$. At thirteen the entire symbol has been
removed up to the higher Lie factors. In particular this covers
positive momentum orders and the outgoing three singleton profiles
$(x,s)=(5,4),(3,5),(1,6)$ at ten vectors. Thus
$\pi_9 BQ_*=0$ through ten before substitution. The [first derivative identity](../spin-contact.md)
and (6) give $d\,\pi_9 BJ=0$ through ten.

Integrate off the independent coefficient jet and use the cyclic
gauge comparison. With nine metric currents the explicit vector
degree on the free point calculation is $27-18-i=9-i$ for
assigned field $i=7,8,9$. The outgoing test requires at most
$10-i$ explicit vectors and is available. Filter first by field
labels and then by the jet orders of the operator arguments. In
the associated terms only the Jacobian acts on their ordinary
indices. All are upper, dual to the scalar-argument derivatives
or the covariant exterior and current jets of $Z$. The operator
indices cancel the input weight before the two loops, each of
which adds five spatial derivatives. Thus the exponent is two.
The [rank-four contraction](../marked-scaling.md#point-assertion)
has base weight $10(2+v+u')\ge20$ with $v$ vertical ghosts and
$u'$ vertical upper indices. The complement has codimension three,
so the point groups in degrees $2,1,0$ vanish. This proves the
projected boundary through nine. Substitution into the primitives
using (3) gives (1).

On the actual $Z'_9$ there is also the tree on a vector of the
coefficient. It adds at most two metric factors to the original
paths, as in (6), and is already one of the exclusions. The
ten-vector pure mark can enter through nine only by a tree,
retaining its fourth trace. Neither observation requires
transport closure of the actual ninth or tenth row separately.

The [finite checks](seven-check.py) run with
`python3 -IB seven-check.py`. The [output](seven-check.log) records
the fully polarized signs at both single marks, including repeated
spatial directions, the support inequalities and wedge test, the
paired cutoff at the minimal permitted Clifford degree, and the
singletons and seven direct-contact bounds. They check the finite
arithmetic of these arguments.
