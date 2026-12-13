# Local rigidity of the two-derivative twist

**Theorem.** Work formally about flat space at a constant pure spinor
ghost. Take the complex classical minimal action of
[Michishita (5.1)](https://arxiv.org/pdf/1606.08171#page=15)
with its Batalin–Vilkovisky pairing. Strip the common normalization
of action and pairing. Choose the Clifford sign $-1$ in that paper
as in the [oriented comparison](../../../../notes/reviews/2026-12-13-cyclic-symbol.md#physical-conventions),
with the physical Chern–Simons term of coefficient $-1/6$. With the [linear identification](symbol.md),
this theory splits by local canonical changes of variables as
the free contractible complement and the interacting twisted model
of [Raghavendran, Saberi and Williams](https://arxiv.org/pdf/2111.03049).
The latter has the usual vector cubic and a **nonzero** potential
cubic. In the conventions of the [physical test](../walker/gauge.md)
its potential coefficient is $g=-a^3$, where $a$ converts a mixed
potential into the three-form after the indicated homotopy.

Locality means polynomial jets at each arity, allowing power series
in field degree. All maps are translation invariant, $SU(5)$
equivariant and homogeneous for the [two gradings](../even-weights/engineering.md).
Use the same integration volume throughout. The argument gives
existence and a recursive construction in these categories. It
concerns classical actions. No measure or loop pushforward is used.

## 1. Split off the acyclic fields

Take the symplectic chain inclusion and its orthogonal complement
from the [polynomial symbol comparison](symbol.md#restoring-the-exact-cyclic-pairing).
The free differential preserves the two summands. Induct on arity
$n$ starting at three. Suppose all interactions of strictly smaller
arity have only twisted fields. In the master equation the brackets
of those interactions also have only twisted fields. The part of
the arity-$n$ interaction containing at least one complementary
field is therefore free-closed modulo total derivatives.

On a polarized monomial with $j>0$ such slots, sum the dual free
contracting homotopy over them with the tensor signs, and divide
by $j$. The anticommutator with the free differential is the identity.
The homotopy commutes with translations, so it descends to integrated
densities even for derivative-dependent contractions. This constructs
an odd local primitive of mass $3/2$ and charge $-5$. Use its
Hamiltonian flow with the sign cancelling this part of arity $n$.
The bracket of arities $n,m$ has arity $n+m-2$. Thus the change
preserves all lower orders and the infinite composition stabilizes
at every arity. Each individual coefficient uses only finitely
many derivatives. Restricting to zero complementary fields now
gives a local symplectic tree morphism into the physical theory.

## 2. Integrated free cohomology at mass two

In arity $n\ge3$ the even free cohomology at mass two and charge zero
is **zero for $n>3$**, and two-dimensional at $n=3$. We prove this
directly on all components.

First polarize into ordered slots, then impose zero total momentum
in all eleven directions. Taking graded symmetries and compact-group
invariants is exact over the complex numbers. Each of the following
reductions is a filtration calculation for a sum of anticommuting
differentials. There are bounded exterior and slot counts at fixed
arity. At any specified mass the derivative count is also bounded.

* In the six antiholomorphic and real directions use the free
  exterior differential first. On field coordinates it contracts
  the exterior labels with each slot's momentum. For each direction
  the first $n-1$ variables are independent. Replacing the last
  exterior generator by the sum over all slots leaves a single
  closed generator. The other $n-1$ form the Koszul resolution
  setting those independent variables to zero. The six surviving
  exterior sums give precisely the components of the wedge
  product of the input fields, by expanding the sums with signs.
  A subset of them may occur. Denote the numbers **missing** by
  $r$ antiholomorphic and $t$ real, with $0\le r\le5$, $0\le t\le1$.
  The holomorphic linear differentials supercommute with exterior
  multiplication and induce their bottom-field formulas with
  the tensor signs.
* Next take the part replacing a density $\nu$ by the divergence
  of a vector $X$ (the linear part of $\mu$). For a single independent
  holomorphic momentum $p$ and $R=\mathbb C[p_1,\ldots,p_5]$, this
  is the injection $R\to R^5$ by the column $p$. Its cokernel
  $R^5/Rp$ embeds in the free module $\Lambda^2 R^5$ by wedging
  with $p$, by exactness of the coordinate Koszul complex.
  Process the first $n-1$ slots before the dependent last one.
  The tensor of these embeddings over $\mathbb C$ is injective
  into a free module over the combined polynomial ring. Slots of
  potential or scalar type just contribute free factors. Hence
  multiplication by any nonzero component polynomial of the
  last momentum $-\sum_{i<n}p_i$ remains injective there. This
  removes the last possible density too. The quotient imposes
  the divergence relation in every vector slot, without division
  by momenta. No torsion-freeness of the **final** quotient is
  required.
* It remains to bound the space before the part replacing the
  potential $\gamma$ by the gradient of $\beta$. Let $n_X,n_\gamma,
  n_\beta$ be the three counts. Put $D=n_X+n_\gamma+2n_\beta$,
  $w=n_\gamma+n_\beta$ and let $h$ count holomorphic derivatives.
  Doubled mass and charge give, respectively,
  $$
  2h-D-w+6-r-t=4,\qquad
  7D+w-2h-20+3r+5t=0.
  $$
  Consequently $3D=9-r-2t$. Since $D\ge n\ge3$, equality forces
  $n=D=3$, $r=t=n_\beta=0$, $2h=1+w$. The only possibilities are
  two vectors and a potential with one derivative, or three
  potentials with two derivatives.

For the mixed case write $u_1,u_2$ for vector polarizations and
$c$ for the covector polarization. The momenta $p_1,p_2,p_3$
sum to zero. The only contractions pair the two upper with the
two lower indices. Remove $p_i(u_i)$ using the divergence relations.
Alternation of the two odd vector slots leaves just
$$
 p_2(u_1)c(u_2)-p_1(u_2)c(u_1).
$$
For three potentials the five lower indices require the volume
determinant. Conservation leaves just
$\det(c_1,p_2,c_2,p_3,c_3)$. It is symmetric in the three inputs
by conservation. These spanning arguments work in the polynomial
quotient itself, since invariants lift before taking the quotient.

Both upper bounds are attained. In the convention of the
[tree equations](../density.md) the mixed representative is the
cubic with vector equation $-\partial_j(\mu^j\mu^i)$, obtained by
pairing this expression with $\gamma_i$. The other is
$\int\gamma\wedge\partial\gamma\wedge\partial\gamma/6$. They are
free-closed separately. In the first case the double divergence
of the skew vector product vanishes. In the second a gradient
variation is a total derivative. The nonholomorphic differential
integrates to zero for both. Test on free cycles at zero transverse
momenta. Take $p_1=0$, $p_2=dz^1$, $u_1=\partial_{z^1}$,
$u_2=\partial_{z^2}$ and $c=dz^2$, with the potential in exterior
degree six and vectors in degree zero. The mixed test gives one
up to the common sign. The [potential test](../walker/cubic.md#complete-linearized-tests)
gives one. Boundaries vanish on both triples, which also separate
the two classes. This proves the cohomology assertion.

## 3. Normalizing the mixed cubic

First use a cubic canonical generator to remove the exact part
of the transferred cubic. Call the remaining mixed coefficient $b$
relative to the usual vector equation. To see $b\ne0$ use two
holomorphic divergence-free ghost solutions, with independent odd
parameters multiplying $\partial_{z^1}$ and
$z^1\partial_{z^2}$. These are local jets, so no condition at
infinity enters. Their bracket is $\partial_{z^2}$.

In the physical holomorphic diffeomorphism ghost the linear map
on a bottom vector is a nonzero scalar $s$ times the same vector.
Mass forbids derivatives, and equivariance gives the scalar.
Nonvanishing follows from the [algebraic generators](symbol.md#two-sixfold-products).
The triangular change adding a higher gauge component to a generator
does not affect its diffeomorphism coefficient. The spinor ghost has
mass zero and cannot receive this linear input of mass $-1/2$
with any integral derivative order. This also excludes the frame
and metric on each linear input.

In [Michishita (3.18)](https://arxiv.org/pdf/1606.08171#page=8)
the equation of the diffeomorphism ghost is its vector bracket
term plus the spinor vector bilinear. No higher antifield term
can occur in this equation of mass zero on the two indicated
linear inputs with the given physical ghost content. In particular
(5.1) has no further diffeomorphism-antifield vertex. The
linearization in any spinor variation has zero holomorphic
component, since $\Gamma^i\epsilon=\Gamma_{\bar i}\epsilon=0$.
The pure square vanishes in every frame. Thus even a quadratic
spinor or frame change makes no contribution. At the coefficient
of the two odd parameters the physical side of the morphism
equation is the nonzero signed bracket times $s^2$, whereas
the twisted side has the same bracket times $\pm sb$. This
forces $b\ne0$ independently of the convention for the ghost sign.

The linear rescaling of $(\mu,\nu)$ by $b^{-1}$ and of
$(\gamma,\beta)$ by $b$ preserves both the pairing and quadratic
action. Pullback makes the mixed coefficient one. Denote the
resulting coefficient of the potential cubic by $g$.

## 4. All orders and the curvature coefficient

Compare with the standard twisted solution containing the
$(1-\nu)^{-1}$ mixed interaction and this $g$. They now agree
through cubic order. At the first different arity the master
equations imply that the difference is free-closed. Section 2
makes it free-exact. An arity-preserving primitive exists within
the invariant subspace and has the two weights needed in Section 1.
The same canonical induction identifies the two solutions at
every arity, without requiring that $g$ already be known nonzero.

The resulting morphism has an isomorphism on zero-momentum
cohomology preserving its pairing. The [metric homotopy and
cubic comparison](../walker/gauge.md) therefore apply, giving
$a\ne0$ and $g=-a^3$ with the stripped pairing. The homotopy
is used to evaluate the classes. The preceding canonical splitting
does not require that homotopy to be symplectic.

For **any** physical correction satisfying the remaining
[covariance and cocycle hypotheses](../walker/local.md#theorem),
one can now substitute the constructed tree map. With the physical
correction parameter $\beta$ of the [phase calculation](../walker/calibration.md)
(distinct from the scalar field), its class has coefficient
$\lambda=a\beta/24$. For $\hbar=2\kappa_{11}^2/\sigma$ this gives
$$
 \frac{\lambda^3}{g\hbar^2}
 =-\frac{\sigma^2}{1024\,24^3\pi^{10}}.
$$
The existence of a full supersymmetric mass-eight physical
correction satisfying those hypotheses remains open here. This
proof also does not compare the two-loop classes away from the
tested cycle.

~~~sh
python -B trees.py | cmp - trees.json
~~~

[Exact checks](trees.json)
