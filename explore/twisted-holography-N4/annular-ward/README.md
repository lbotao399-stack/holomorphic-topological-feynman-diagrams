# A normalized D3 annulus for the matter rescaling

For the first handle correction see the [two marked annuli](../annular-handle/README.md)
and the [absolute Ward reconstruction](../annular-handle/ward.md).
The displaced marked source and its local contact prescription are
part of the input.

Consider the one-loop [cochain benchmark](../independent_bulk_reconstruction/README.md#one-loop-normalization).
There is a way to calculate it by an equivariant closed-channel
diagonal on the punctured fivefold. The external source is a marked
**pair** of D3 letters. In particular neither of the ghosts is a
regular scalar state of the closed theory.

Use the flat holomorphic B-model, the Koszul D3 brane, its dual, and
the complex-oriented Chern character in the diagonal trace. Use
the tangent volume, inverse pairing and ordered contraction of the
[pinned paper](../../../sources/LLC_main.tex#L143). The annular
part of the Ward differential on these sources, in its convention, is
$$
 Q_1\operatorname{Tr}(\gamma^i\beta_i)
   =\frac{g^2N}{64\pi^2}
      \operatorname{Tr}\big((\partial_{+\dot a}c)
                            (\partial_+{}^{\dot a}c)\big).
$$
There is no sum on $i$. This is for $\mathfrak{su}(N)$ with fundamental
trace $\operatorname{Tr}(t_A t_B)=\tau\delta_{AB}$, $\tau=1/2$.
The coefficient is for one power of the quantum parameter multiplying
one contraction beyond tree level.

Here the closed channel is the local annulus trace with the graph of
a normal rotation at its seam. We give the two disk characters, the
closed diagonal and the local contact below. The calculation uses
the rank and the degree-four terms of the two disk characters and
a unit linking integral. An independent [heat-sewing check](contact.md)
identifies that local trace with the contracted cochain in precisely
the specified prescription. It is important to specify this step
because the source is not classically closed.

This gives a genus-zero closed-channel result with one empty color
face. It does not give the one-handle, zero-flux correction, the
coefficient $6/N^2$, or an equivalence of interacting observables
on the entire punctured background. In particular the construction
uses an equivariant annular trace for a marked brane observable.
It does not posit that the ordinary, untwisted bulk state differential
alone sends a normal Euler vector to a Laurent scalar.

The [punctured-space solution](backreaction.md) realizes this marked
charge by an explicit source and two bulk brackets. At fixed rank the
linear response cancels. The scalar at second order is a nonzero
class killed by the descendant parameter. Its normalization uses
the unit-winding line character at the brane.
[Independent orientation and coefficient audit](../../../notes/reviews/2026-12-13-annular-source.md).

The [complete quadratic calculation](quadratic.md) determines all
25 undifferentiated singlet sources in this prescription. There
are thirteen nonzero rows and the map has rank eight. The
[normal heat check](../../../notes/reviews/2026-12-13-annular-heat.md)
and [independent Laurent and superfield calculation](../../../notes/reviews/2026-12-13-annular-quadratic.md)
test the seam, ordered signs and all 25 outputs.

## 1. The insertion and its classical companion

Use tangent coordinates $z_a=x^{+\dot a}$ and normals $w_1,w_2,w_3$
on the fivefold. The brane is $w=0$. The complex orientation on the
normal space is fixed by the unit residue of
$dw_1dw_2dw_3/(w_1w_2w_3)$, integrating on the ordered three-torus
and dividing by $(2\pi\mathrm i)^3$.

Resolve the structure sheaf of the brane by the complex $K$ with
three exterior generators and differential contraction against $w$.
Its endomorphism cohomology is the exterior algebra on the three
contractions $\theta_i$. Indeed, composing with the augmentation
$K\to\mathcal O_{w=0}$ computes the same derived endomorphisms,
and the differential after composition vanishes. The ordered
contractions act as the dual exterior basis there. The cyclic pairing
takes the coefficient of $\theta_1\theta_2\theta_3$.
This is the D3 algebra of
[Costello and Li, §§7.2–7.3](https://arxiv.org/pdf/1606.00365#page=36).
The Chan–Paton space $E$ is fundamental of rank $N$. Use the
following identification with the matrix field of the
[component action](../../../sources/LLC_main.tex#L4770),
where the index triple runs over cyclic permutations of $(1,2,3)$.
$$
 C=A+\sum_i\theta_i\gamma^i
       -\sum_{(i,j,k)}\theta_j\theta_k\beta_i
       +\theta_1\theta_2\theta_3 b/(\mathrm i g),
 \qquad A=\mathrm i g c.
$$
The cyclic kinetic and cubic traces have coefficients $1/(2\tau)$
and $1/(3\tau)$ with $\Omega=2dz_1dz_2$. They fix the two-letter
pairing and $Q_0 C=C^2$. In particular for the quadratic mark
$O_i=\operatorname{Tr}(\gamma^i\beta_i)$ the tree companion is
$$
 Q_0 O_i=-\operatorname{Tr}\big(\gamma^i[\gamma^j,\gamma^k]\big).
$$
This follows by moving the odd differential through each $\theta$.
The two gauge variations cancel by cyclicity. The cubic companion
is retained in the source prescription.

On the normal exterior algebra let $V_i$ act by $+1$ on $\theta_i$,
$-1$ on $\theta_j\theta_k$, and zero otherwise. The seam of the
annulus with the quadratic mark acts by $\tau V_i/2$ inside a
supertrace, which counts exterior degree modulo two. To see the
normalization, the inverse kinetic pair on $\gamma^i,\beta_i$ is
the negative of both cross derivatives by the
[component kernel](../../../sources/LLC_main.tex#L1564).
Each ordered orientation of the Hessian of $O_i$ gives $-\tau$
on that pair. Closing the two ends is an unordered contraction with
factor $1/2$. In normal exterior degree one the trace sign is negative,
and in degree two it is positive. Thus the two entries of the mark
are $\tau/2,-\tau/2$ as asserted. With just tangent gauge waves on
the tube the same operator acts on both summands, the adjoint
action on $\operatorname{End} E$. Moving one even group element
through that action is legitimate. The operator $V_i$ need not be
a derivation of the cubic disk algebra.

Here is an explicit representation requiring only nonsingular
geometric seams. Put $\zeta=\exp(2\pi\mathrm i/15)$ and use $25$
rotations with eigenvalues
$$
 r_1=\zeta^{1+3a},\qquad r_2=\zeta^{1+3b},\qquad
 r_3=(r_1r_2)^{-1},\qquad 0\le a,b<5 .
$$
Every rotation preserves the volume and has no fixed normal direction.
Let $r$ act on the three contractions with these eigenvalues. Then
$$
 V_i=\frac1{25}\sum_{a,b=0}^4(r_i^{-1}-r_i)\,r
$$
on **all** exterior degrees. The weights are the trivial character
twice, the three $r_i$ and their inverses. The seven distinct exponent
pairs modulo five stay distinct, so the formula is finite character
orthogonality. This identity is used linearly in the trace. The normal
space is not divided by a finite group and no new states are added.

## 2. Two boundary characters and the punctured diagonal

Each summand is a geometric trace. The local fixed-point kernel
for a normal seam $w\mapsto r^{-1}w$ is the Cauchy diagonal
restricted to that graph. With angular normalization as above it is
represented on the punctured normal space by
$$
 U_r=\frac{1}{\prod_{\ell=1}^3(1-r_\ell^{-1})w_\ell},
$$
where the denominator means the product of the three differences
$w_\ell-r_\ell^{-1}w_\ell$. The formula follows by taking the
three one-variable Cauchy kernels $1/(w_\ell-y_\ell)$ first,
then $y_\ell=r_\ell^{-1}w_\ell$. Equivalently, integration along the
link gives the reciprocal determinant of the graph intersection.
For the categorical trace convention see
[Kondyrev and Prikhodko, §3](https://arxiv.org/pdf/1607.06345#page=17).
Here the local kernel needs no properness assumption on the
fivefold. One can verify its trace coefficient by first taking
independent contractions $|r_\ell^{-1}|<1$. The trace on normal
Taylor monomials is the product of the geometric series, whose
rational continuation is regular at every rotation used above.

The same result follows with the normal heat regulator. Put
$g_\perp=r^{-1}$. The scalar Gaussian on the graph
$(w,g_\perp w)$ integrates to $1/|\det(1-g_\perp)|^2$ by changing
variables to $(1-g_\perp)w$. The normal antiholomorphic exterior
supertrace contributes $\det(1-\bar g_\perp)$, leaving precisely
$1/\det(1-g_\perp)$. Unlike the tangent kernel at the mark this
is an ordinary normal supertrace. Commuting the normal adjoint
Dolbeault operator with the Koszul differential or its dual gives
only terms lowering normal antiholomorphic degree. Any such insertion
has zero supertrace, since no term raises that degree. Thus this
calculation gives the same factor at every positive heat time.

The Koszul resolution has exterior generators transforming by
$r_\ell^{-1}$, so its differential commutes with the seam. At the
normal fixed set the differential vanishes. Its two disk characters
are exactly
$$
 \prod_\ell(1-r_\ell^{-1})\operatorname{Tr}_E
             \exp\!\left(\frac{\partial A}{2\pi\mathrm i}\right),
 \qquad
 \prod_\ell(1-r_\ell)\operatorname{Tr}_{E^\vee}
             \exp\!\left(\frac{\partial A^\vee}{2\pi\mathrm i}\right).
$$
Here $A^\vee=-A^{\mathsf T}$ on the dual, and $\partial$ is the
tangent holomorphic exterior derivative with differentials on the
left. The exterior products follow by supertracing each two-term
resolution. The exponentials are the tangent characters of the
Chan–Paton connections. In the holomorphic presentation the mixed
curvature with a holomorphic leg is $\partial A$. In particular,
for two odd gauge variations one can take two parameter differentials
as the two odd variables and a pure-gauge family $h^{-1}d_{\rm par}h$
in the parameter directions, with the connection zero in holomorphic
directions. At the identity family the two first variations are
arbitrary, the parameter curvature vanishes by Maurer–Cartan, and
the mixed curvature is precisely the indicated derivative. This
gives the two-ghost component, including its wedge sign.

The normalization of the character is that a line with one unit of
winding has first Chern number one, since integrating its logarithmic
transition derivative around the circle gives $2\pi\mathrm i$.
For two tangent planes the two degree-one characters multiply.
Consequently the coefficient on the squared curvature of one line
is $1/(2(2\pi\mathrm i)^2)$, also obtained by expanding the
exponential. Polarization and the trace give the same expression for
matrices. No tangent curvature factor enters on the flat patch.
This is the characteristic coupling of the index calculation.
[The local comparison](contact.md) derives its magnitude independently
from the normalized tangent diagonal. In particular there is no
unspecified normalization of a singular disk field relative to a
regular deformation.

Multiplying the two characters into $U_r$ gives
$$
 \frac{\prod_\ell(1-r_\ell)}{w_1w_2w_3}
 \operatorname{ch}(E)\operatorname{ch}(E^\vee).
$$
The normal identity holds before the tangent ghosts are chosen.
It is also a direct check of the annulus trace. Composing with the
augmentation of $K$ instead gives the exterior trace
$\prod_\ell(1-r_\ell)$ on the open states. Thus replacing the two
characters and the closed diagonal by the open resolution is exact
at each seam, including for the linear combination specifying the
source. The tangential degree-zero term of one disk gives its rank
times the unit Laurent class. Paired with the complementary tangential
two-form, this is the rank times the tangent bivector flux in the
volume dictionary. The degree-two term uses the scalar Laurent
class. Both normalizations come from the same diagonal.

Writing $\langle\cdot\rangle$ for the average over these $25$ rotations,
one obtains
$$
 \left\langle(r_i^{-1}-r_i)\prod_\ell(1-r_\ell)\right\rangle=-2 .
$$
Indeed $\prod(1-r_\ell)=\sum(r_\ell^{-1}-r_\ell)$.
The tangent two-form of the two disk characters is
$$
 \operatorname{ch}_2(\operatorname{End}E)
 =2N\operatorname{ch}_2(E)-\operatorname{ch}_1(E)^2 .
$$
This accounts for the two possible occupied disks and the separated
one-leg disks. On traceless waves the latter term vanishes. The
formula for general matrices kills a central wave against any wave,
as required by decoupling. Thus no test by central external states
is needed.

## 3. Local normalization and chain equation

With the indicated normal mark the residue is
$-\tau\operatorname{ch}_2(\operatorname{End}E)$. In converting this
complex-oriented trace to the ordered local cochain there are two
further minus signs. The tangent volume is reversed in the Euclidean
integral of the paper and its ordered Wick convention puts all
propagator forms to the left of the fibre contractions. The
[contact calculation](contact.md) verifies the two signs separately.
The resulting cochain is therefore
$$
  -\tau\operatorname{ch}_2(\operatorname{End}E)/\Omega .
$$
The division extracts the holomorphic two-form coefficient in
the given volume. With
$\epsilon^{\dot+\dot-}=+1$ from
[the original convention](../../../sources/LLC_main.tex#L143),
$$
 \begin{aligned}
 \operatorname{Tr}_E(\partial A)^2
   &=-2\,dz_1dz_2\operatorname{Tr}_E(\partial_1 A\,\partial_2 A)\\
   &=2g^2\,dz_1dz_2\operatorname{Tr}_E(\partial_1c\,\partial_2c),\\
 \operatorname{Tr}_E((\partial_{+\dot a}c)(\partial_+{}^{\dot a}c))
   &=8\operatorname{Tr}_E(\partial_1c\,\partial_2c).
 \end{aligned}
$$
Using the fundamental trace on the right and the adjoint character
on the left gives
$$
 -\frac{\tau}{\Omega}\frac{2N}{2(2\pi\mathrm i)^2}
          \operatorname{Tr}_E(\partial A)^2
 =\frac{\tau g^2N}{4\pi^2}\operatorname{Tr}_E(\partial_1c\,\partial_2c)
 =\frac{g^2N}{64\pi^2}
          \operatorname{Tr}_E((\partial_{+\dot a}c)(\partial_+{}^{\dot a}c)).
$$
This agrees with [the separately calculated component](../../../sources/LLC_main.tex#L4064).
Earlier scalar-bracket probes using the opposite dotted epsilon
must change their coordinate conversion before comparison.

The comparison here is on the subcomplex generated by the marked
quadratic, its tree companion and the two-ghost current, and their
translations. At tree order the open ends are the exterior-algebra
insertions of Section 1 and the gauge two-form is read by the unit
residue of Section 2. The multiplication failure of the normal
mark gives the cubic companion. It is the same failure on the
resolved disk since the contractions multiply as exterior generators
already on $K$. Thus the order-zero map respects $Q_0$ even on
the nonclosed quadratic. For the order-one equation one must check
possible composite redefinitions. In the heat prescription with
no added finite contacts an uncut one-loop local correction with
$v$ ordinary cubic vertices has $v+1$ propagators of antiholomorphic
degree one and $2v$ integrated directions. On zero-form external
jets it requires $v=1$. For the quadratic mark that leaves one
external leg, whose invariant linear trace vanishes for
$\mathfrak{su}(N)$. The cubic companion would need two
$\beta$ attachments at the same cubic vertex. There is no such
vertex. Internal contractions of two $\gamma$ letters vanish.
The two-ghost mark likewise has no vertex with two $b$ attachments.
Consequently the order-one change of source and its value on the
tree companion both vanish on the stated comparison. This check
excludes moving the measured coefficient into that change of source
in this prescription.

Finally the two-ghost term is closed by differentiating $Q_0 A=A^2$
and taking the cyclic trace. The cubic companion is closed by gauge
invariance and has zero one-loop term because two $\gamma$
derivatives already need four odd coordinates. Ghost-only inputs
also have zero one-loop term. These statements verify the order-one
chain equation on the indicated marks. They do not determine
contacts on arbitrary unprotected products.

## Reproduction

Run the [exact replay](ward.py) from this directory.

~~~sh
python -B ward.py | cmp - ward.json
~~~

The [receipt](ward.json) tests all exterior states by cyclotomic
arithmetic, every pair of matrix units through rank six, the three
cut polynomials by exterior expansion and 343 triples of heat
parameters. The geometric trace with a marked source is the input
to the comparison. It supplies no independent interacting closed-field
action on arbitrary punctured-space observables.
