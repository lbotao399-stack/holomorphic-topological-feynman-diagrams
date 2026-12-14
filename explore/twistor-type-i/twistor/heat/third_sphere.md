# The third sphere and all pure local data at degree one

Keep the regular minimal type-I complex and the [first-chart disk
choice](closed_next.md#affine-disk-choice). Use the corrected first
sphere in that chart and the [full second sphere](closed_ward.md).
The asymmetric choice fixes the reference connection used here.

**Theorem.** In addition to the local initial values through topology
degree zero one can prescribe local initial values at degree one
on every coefficient with no open flags. This includes arbitrary
smooth two-forms and moving scalar insertions. The same solution
satisfies the full master and transport equations at positive
length. We give a finite linear construction of the additional
holomorphic initial cubic. Locality at degree one on coefficients
with open inputs is a separate problem.

The first algebraic step has a short inverse. In particular no
identity relating the overall sign of a two-loop theta diagram
to that of a one-loop sphere box is needed to show existence.
The values of the cubic use the signs of the actual heat graph
contractions throughout.

## The remaining four-vector tensor

Use the [degree-one equation](closed_next.md#the-pure-equation-at-degree-one)
and first make the prescribed geometric choices at one, two and
three two-form slots. Write $D_L$ for the pure defect and $S_L$
for the leading sphere trees at heat time $L$. At four vector
slots the defect is independent of $L$, because attaching a
leading sphere tree increases the vector count and the lower
defects vanish. At infinity it is the four-slot part of a free
differential. It is therefore Dolbeault closed, since the scalar
part would have to act on the vanishing three-slot defect.

The local four-slot limit has no fixed antiholomorphic forms.
Move derivatives off one vector label **before** testing the
coefficient. As in the [second sphere](closed_ward.md#the-four-vector-equation)
each coefficient then has all its partial derivatives in
$p=\partial\log(1+|y|^2)$ equal to zero. Evaluate at the reference
$p_0=0$ in the chart $Z_0=1$. Each term of the geometric initial
primitive at three slots vanishes in this evaluation, including
holomorphic derivatives and scalar variations. This also holds
for the geometric part of the second sphere.

The four remaining contributions are exactly the following,
with the assignments and graph divisors of the degree-one
equation.

1. Sew the corrected first sphere to the holomorphic second sphere
   by one closed line.
2. Use the leading closed box with one leading sphere replaced
   by the first correction.
3. Use the open box with one of the four disks replaced by the
   [adjusted disk](closed_next.md#affine-disk-choice). The
   quadratic vertex with no vector would require five sites,
   where its mark vanishes.
4. Use two gauge cubics and four leading disks in the
   [six-site theta rule](theta6.md). Sum all seven possible
   positions of the heat pair.

All four are finite holomorphic differential operators.
For the loops only the flat terms of the short-time expansions
at these site counts survive. In particular, derivatives of
the smooth multipliers in the two-loop calculation are taken
on both gauge sites too. On other charts we use the single
operator obtained by pullback. We will not repeat the
four-slot calculation with a new reference in each chart.

Put $z=Z_1/Z_0$, $e^T=z^2G$, $G=(1-\lambda F^2\phi)^{-1}$,
$U=e^T u$ with $\iota_u dy=\eta$ for the regular two-form
and affine volume $dy$. Factoring out $\lambda^5$, the resulting
integrated tensor has a representative of the form
$$
        \int e^T P(U,\partial U,\ldots,\partial T,\ldots)\,dy,          \tag{1}
$$
of degree four in $U$ and ten in holomorphic derivatives.
Here $P$ is a sum of invariant contractions. Every occurrence
of $T$ within $P$ is differentiated. This assertion follows
also before anchoring, as can be checked separately on the four
terms.

* The first sphere contributes $e^{-T}$, the two differentiated
  vector slots across the bracket supply $e^{2T}$, and the second
  sphere has no extra scalar factor. The derivative count is
  $3+6+1$.
* On a closed box the first correction contributes $e^T$
  after taking its Hessian, three derivatives above leading.
  The count is three from the flat Gaussian determinant,
  four from closed lines and three from the correction.
* The corrected open disk has $e^T$ times the affine
  [first scalar operator](../../../physics/anomalies/ks-exchange/first_scalar.md).
  The two terms with $q=\partial\log z$ outside $\partial T$
  cancel at the reference. Counting the derivatives on its
  scalar and gauge slots gives $3+3+4$.
* Each trivalent open site contributes $e^{T/2}$ and the
  four insertions use $U$. The two determinants and four
  derivatives give $6+4$.

Moving derivatives by parts preserves these properties.
In particular (1) contains no distinguished normal other
than through the change of fields. We next regard $T$ and
$U$ as independent formal variables. The validity of doing
this for the consistency identity is proved below.

## Consistency without a comparison of regularizations

On pure closed data through this degree,
$$
                   QD_L+\{S_L,D_L\}^c_L=0.                           \tag{2}
$$
To check this at positive time, apply the square of the free plus
heat pair operator to the exponential of the interaction and
divide by that exponential. The linear action on the defect is
the free plus heat pair operator and the cross pair with the
interaction. There is no quadratic term in the odd defect.
Through degree zero all defects vanish. A new pair on a
degree-one defect would raise the degree. A leading open
bracket leaves open flags, hence cannot contribute. This
proves (2) and uses no degree-one equation at positive open
arity. Equivalently at fixed positive time set the unknown mixed
vertices of degree one to zero in this calculation. The result
on the chosen coefficients is unchanged.

Take the local limit also on five slots. The estimates for
[closed insertions](closed_next.md#one-corrected-sphere-on-a-cycle),
[open insertions](open_next.md) and [two cycles](theta_uv.md)
apply on smoothly converging test fields. A rooted $S_L$
on the heat edge is just such a test. Every five-slot defect
has zero local limit. Indeed the tree terms in the local
equation have at most four vector slots, and at five vectors
the loops would require at least five sites for a single cycle
or seven for the theta. The same argument applies at higher
arities. Thus (2) gives on (1)
$$
  \delta\int e^T P\,dy=0,\qquad
  \delta T=\operatorname{div}_{dy}U-U(T),\qquad
  \delta U=-U^i\partial_i U.                                         \tag{3}
$$
These formulas divide the non-Dolbeault part by $\lambda$.
There is no change from an undetermined five-slot contact.
In particular (3) holds for the **actual** signs of the marked
integrals, whether or not they have been computed separately.

To see that (3) holds as a translation-invariant identity, first
move all derivatives off a fixed vector. The coefficients of
the resulting operator in (3) are $e^T$ times polynomials in
jets of $U$ and positive derivatives of $T$. At a point away
from the divisors one may prescribe all jets of the regular
fields independently. The transformation to $U,T$ is triangular
in jet order with invertible diagonal after adjoining
$\lambda^{-1}$. More explicitly one may take scalar value zero
at that point. Each new positive-order scalar jet in $T$ then
has coefficient $\lambda z^2$ plus terms using only lower jets,
and $U$ has coefficient $z^2$ on the corresponding vector jet.
In the anchored equation $e^T=z^2$ there, so the polynomial
vanishes on all independent jets. One may use this argument
formally because the anchored expression only has finite
derivative order. This proves (3) without assuming a choice
of heat kernels on noncompact affine space.

## Why the primary obstruction vanishes

Set
$$
     \varphi=1-e^{-T},\qquad v=e^{-T}U .
$$
These are affine variables for an algebraic calculation. The
scalar rule gives $\delta\varphi=\operatorname{div}_{dy}v$.
Write $\delta=d+b$ where $d$ has this scalar rule and $dv=0$.
The remaining derivation $b$ vanishes on $\varphi$ and is
quadratic in $v$, with nonnegative scalar degree. It is the
leading affine sphere bracket, or follows directly by
differentiating $e^{-T}U$ in (3). The two rules in (3) give
$\delta^2=0$ by the product rule and the divergence cocycle.
In particular conjugating the variables introduces no inverse
power of a differentiated scalar or vector.

At $\varphi=0$ the four-slot expression is alternating on
four vector waves with covectors $k_0,k_1,k_2,k_3$ of sum
zero. The common determinant factor is $\det(k_0,k_1,k_2)^2$.
Indeed ten covectors and four vectors give four pairings and
two determinants. Pairs of oppositely oriented alternating
tensors reduce to ordinary permutations by the determinant
identity. Any nonzero momentum determinant equals the basic
one up to sign. Thus it remains to test the alternating part
of products $\prod_i v_i(k_{a_i})$ with each $a_i$ in
$\{0,1,2\}$. There is no other relation on these products:
the three independent covectors may be a basis.

On transverse inputs the row of four pairings for $v_i$
has zero in place $i$ and sum zero. Under permutations fixing
$i$ it is the two-dimensional sum-zero representation on the
other three letters. In the tensor product over all four slots
the character on a permutation is the product over its cycles
of the trace after going around that cycle. This follows by
using a basis in each slot and summing diagonal entries.
For a cycle of length $l$ the returning action is that of the
$l$th power on the three other letters, of trace the number
of fixed other letters minus one. The resulting traces are

| Cycle type | Count | Sign | Transverse trace | Unrestricted trace |
|---|---:|---:|---:|---:|
| $1111$ | 1 | 1 | 16 | 81 |
| $211$ | 6 | −1 | 0 | 3 |
| $22$ | 3 | 1 | 4 | 9 |
| $31$ | 8 | 1 | −2 | 0 |
| $4$ | 6 | −1 | 2 | 3 |

For the unrestricted case use the number of all four fixed
letters of the power minus one. The two alternating
multiplicities are therefore
$$
 \frac{16+12-16-12}{24}=0,\qquad
 \frac{81-18+27-18}{24}=3 .                                         \tag{4}
$$
In particular every invariant of the required type vanishes
on the transverse locus. This argument uses the even determinant
power. With an odd power the transverse multiplicity would
instead be one.

## An explicit first step

Here are the three rows that suffice to cancel any such
four-vector defect. In its scalar-free tensor read the
coefficients $a,b,c$ of the products indexed by
$0001,0010,0012$ after eliminating $k_3$ and removing the
common determinant square. Digits are the indices of the
covectors paired with successive vector slots. For three
vectors and a fourth scalar label take the **sum** alternating
over the three vector labels, permuting their momenta too,
of the products indexed by $001,100,120$, respectively,
times the same determinant square. Their $d$ matrix on the
three rows is
$$
 \begin{pmatrix}
 0&1&0\\2&0&0\\2&-1&3
 \end{pmatrix}.
$$
Indeed insert the scalar at $i$ with factor
$(-1)^i v_i(k_i)$, keep the others in order, and replace each
remaining $k_3$ by $-k_0-k_1-k_2$. Consequently the
one-scalar action coefficients on these three sums are
$$
              -b/2,\qquad -a,\qquad (-a+b-c)/3 .                     \tag{5}
$$
The scalar-free action at this order is zero by momentum
conservation on three labels. The nonzero determinant of
the matrix and (4) already prove (5) on the full space. The
[integer calculation](third_sphere.py) also verifies the
matrix identity on all $81\cdot81$ entries before imposing
any transversality.

## Six differentiated logarithmic slots suffice

Write $A$ for the action still needed, removing $\lambda^4$
and using normalized variables $v,\varphi$. We want
$\delta A$ equal to minus (1). Treat this as an equality
of integrated coefficients with total momentum conservation
and all graded symmetries imposed. Put $A_0=0$, and use the
one-scalar solution (5). Suppose coefficients of $A$ through
$s$ scalars have killed the defect at all lower scalar counts.
At $s$ take the current residual $E_s$. At $s>0$ one has
$dE_s=0$ by (3) and $\delta^2=0$, taking the part with
$s-1$ scalars, since $b$ cannot decrease the scalar count.
The [polynomial exactness theorem](../../../physics/anomalies/ks-exchange/koszul.md)
then gives $d A_{s+1}=-E_s$. In particular the primitive can
be chosen invariant with the graded permutation conventions
and with exactly nine holomorphic derivatives, since $d$
adds one derivative. These are finite systems at every order.

For clarity we make the choices compatible with constant
insertions. For polarized tensors let $\partial_0$ insert
an extra scalar of momentum zero. Require
$$
                    \partial_0 A_{s+1}=(s+4) A_s .                    \tag{6}
$$
Indeed replacing $\varphi$ by $\varphi+c$ amounts to factoring
$1-c$ out of $1-\varphi-c$. In (1) the four $U$ and $e^T$
give five factors of $(1-c)^{-1}$ and the remaining
$\varphi$ becomes $\varphi/(1-c)$. Thus the defect has the
analogous rule with $s+5$. In the action there are three
$U$ factors instead. The nonlinear vector substitution
$b v$ has exactly one factor of $(1-c)^{-1}$ under this
change, as seen by differentiating $e^{-T}U$ using (3).
Hence $bA$ has the defect rule through the last constructed
scalar count. The linear $d$ commutes with constant insertion.
The first step of (6) holds because at zero scalar momentum
three balanced momenta give zero determinant.

If a solution at $s+1$ violates (6), the difference on the
two sides of (6) is $d$-closed, by these rules applied to
the preceding equation. For $s>0$ it equals $dQ$ for a
local $Q$ with two vector slots and $s+1$ scalars. Lift $Q$
to $\widetilde Q$ by adjoining an undifferentiated scalar.
More precisely eliminate one vector momentum, then for
each monomial hitting $j$ different scalar slots, average
over the new scalar permutations and multiply by
$(s+2)/(s+2-j)$. This counts exactly those placements where
the zero momentum lands in a free slot. Alternate the choice
of vector anchor with its original signs. Thus
$\partial_0\widetilde Q=Q$. Subtracting $d\widetilde Q$
restores (6) and preserves the equation. This is the
[constant insertion construction](../README.md#a-homogeneous-choice-in-the-flat-scalar-recursion)
at the new weight.

We now show that this procedure defines a **finite** formula
in $T$. Anchor at a fixed vector slot. Integration by parts
then removes all ambiguity from total derivatives, and (6)
gives the formal identity
$$
 A(v,\varphi+c)=(1-c)^{-4}A(v,\varphi/(1-c)).
$$
In this formula one can evaluate the anchored jet polynomials
at a point, so the equality applies also to the undifferentiated
scalar variable independently of all its derivatives. In the
variables $U,T$ it states that $e^{-T}A$ is invariant under
constant shifts of $T$ at fixed $U$. Indeed replacing $T$
by $T+t$ at fixed $U$ multiplies $v$ by $e^{-t}$ and takes
$\varphi$ to $1-e^{-t}+e^{-t}\varphi$. The three vector
arguments then remove three of the four powers of $e^t$.
Hence
$$
              A=\int e^T P_3(U,\partial U,\ldots,\partial T,\ldots)\,dy
                                                                         \tag{7}
$$
with exactly nine derivatives in $P_3$ and none of its $T$
slots undifferentiated. One can average the anchor choices
to keep alternation explicit.

There are three vector pairings and two determinants. If
$n$ differentiated copies of the same even scalar occur, at
least $2n-9$ of them are single derivatives. Identical scalar
gradients can occupy at most one position in each determinant
and at most three further vector pairings. For $n\ge8$ this
is impossible. For $n=7$ there must be exactly five single
derivatives, two second derivatives and no derivatives on
any vector. Then all three vectors are paired with that same
gradient and alternation kills the product. Thus **$n\le6$**.
The argument after identifying equal inputs gives the
polarized result by differentiation.

For a finite implementation one may solve (3) on expressions
(7) with this bound directly. Take all contractions of three
vectors, $0\le n\le6$ scalar slots and nine derivatives
using two determinants. Differentiate by (3), pull out
$e^T$, anchor one vector by parts with the full derivative
of the density, and equate coefficients of independent jets.
The preceding proof gives consistency of this single finite
system. Alternatively in the scalar recursion fix the solutions
through six scalars, change variables and recover all terms
of $P_3$ from those six orders and the constant term. Higher
orders cannot modify them since $\varphi=1-e^{-T}$ has no
constant term. Formula (6) guarantees an extension of those
choices to every order. All equations with free choices can
be solved by rational row operations on the invariant
coefficient matrix, taking free coordinates zero in any fixed
ordering. The right hand sides are the specified local
amplitudes. No independence assumption on their constants
is involved.

## Return to the curved solution

Use $\lambda^4 A$ in the first chart with the physical
$U,T$. A term with $s$ physical scalar labels has string
exponent $s+4$. In regular variables its coefficients are
of the form $z^{8+2s-a}$ times invariant tensors with $a$
normal covectors. At most three normals can enter the vector
pairings and at most one per determinant. Thus $a\le5$ and
every power is at least $3+2s$. The
[projective jet rule](../auxiliary/transport.md#spaces-preserved-by-inversion-and-by-contact)
gives the same bound on the second chart by pullback.
Together with the holomorphic extension across the missing
codimension-two locus this proves regularity of (7).
There is no zero-order logarithm in the prescription.

The Dolbeault variation of the new cubic is zero. Its nonlinear
variation and the scalar substitution cancel (1) by construction.
With the lower defects already zero, the four-slot identity
holds at every length by tree transport. Induction on the number
of vector slots then proves the pure degree-one equation at all
arities since all higher local sources vanish. At infinity the
entire pure degree-one datum is now free-closed. Choose zero
for the mixed part at degree one and all higher parts at
infinity, retaining all calculated lower boundary data.
The free differential preserves the number of open slots.
The [inverse transport](forward.md#one-positive-length-solution-with-both-initial-values)
gives one solution. The degree count bounds every new insertion
by charging it three units relative to a leading sphere, also
for a unary insertion. Unknown mixed degree-one data cannot
affect the pure solution under transport, by the open flag
count in the degree-one equation. This proves the claimed
initial values.

The [matrix receipt](third_sphere.json) can be replayed with
SymPy.

~~~sh
python3 -B third_sphere.py | cmp - third_sphere.json
~~~
