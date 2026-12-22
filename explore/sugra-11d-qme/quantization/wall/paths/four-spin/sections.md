# Transport on the sections at eighteen gauge letters

Use the [projective line](bundle.md) at determinant nine. The sheaf $\mathcal H^{18}$ is the unshifted gauge cohomology sheaf of degree eighteen, including the canonical line twist. At the point let $\mathfrak n$ be the nonlinear divergence-free vector fields, starting in Taylor order two. Take cochains relative to the linear fields, i.e. $\mathfrak{sl}_5$-invariant cochains on $\mathfrak n$. We prove
$$
 H^1\big(\mathfrak n,H^0(\mathcal H^{18})\big)^{\mathfrak{sl}_5}=0
$$
at the stated determinant. The inner superscript denotes sections, the outer one Lie algebra degree. In particular the result includes sections supported at a root.

## The local factors

Filter by increasing spatial degree off the cycles as in the [single-axis calculation](axis-local.md#the-local-subcomplex). Use the whole sheaf in this filtration. At each stalk its associated factors at degree $q+\ell$ are tensors with all jets of $s$ identical closed two-forms $D$ and $r$ identical closed four-forms $C_4$. Here
$$
                 q=18-2s-4r
$$
counts the open letters and $\ell$ is the additional momentum degree. The nonlinear fields act only on the currents. This calculation applies over the local ring, including the cohomology killed by powers of its uniformizer.

For the passive part, the [local Koszul bound](local.md#local-calculation) gives the following possible factors up to linear subquotients.

* Exterior words of lengths two through five, with $\ell=0$.
* One factor of shape $(\ell+1,1^{n-1})$ on $1\le n\le5$ singleton slots and further exterior words of lengths two through five.

Use the latter inside one symmetric strip of size $\ell+1$ times an exterior column of length $n-1$ and the other words. Thus besides a possible single strip there are at most $q/2$ exterior columns. A quadratic vector needs the [passive type before insertion](quadratic.md) $(10,9,9,9,7)$ on all other labels together, so $\ell\le9$ in every contributing type. Vanishing on quadratics suffices by generation. All linear subquotients are taken on the passive factors only. The isotypic multiplicity spaces over the local ring tensor the same finite-dimensional complex over the ground field.

## A bound by three strips

Select the current with more copies, choosing either in a tie. If both counts vanish the coefficient degree is at most $18+9<44$, so there is no quadratic restriction. Otherwise denote the number of copies of the other current by $k=\min(s,r)$. Let $\delta=1$ if the passive strip is used, 0 otherwise. Then
$$
                  k+\delta\le3.
$$
Indeed $k\ge3$ forces $s=r=3$, exhausting all eighteen letters. In particular this case has no passive strip.

Take a relative one-cocycle and restrict to a quadratic vector. If the other current has Taylor orders $d_i$, $1\le i\le k$, its $i$th factor has a symmetric strip of length $d_i+1$. For a two-form use the potential with one remaining exterior index and for a four-form use a three-form potential. This is the [closed-form symbol](../../current.md#integration-and-gradient-shifts), or follows by the polynomial Poincaré lemma. Write $d$ for the sum of these $k$ orders. Remove all $k+\delta$ strips from the required type $(10,9,9,9,7)$ by Pieri. The remaining diagram contains rows $k+\delta+1$ through five shifted up. Thus, for $k+\delta>0$,
$$
          d+\ell+k+\delta\le 10+9(k+\delta-1),\qquad
          d+\ell\le 1+8(k+\delta)\le25 .
$$
For zero strips $d+\ell=0$. The bound is on the **sum** of orders and holds including the hook. It uses an upper bound before any symmetrization of identical currents.

Use the submodule $d+\ell\le25$. It is invariant under transformations fixing the point. In particular all nonlinear vector actions only lower the current orders or give zero, and the passive action is linear. The whole cocycle takes values in the submodule by generation from the quadratic restriction. Filter further by increasing $d$. In the graded action the other current jets have just their Jacobian action, and the selected current still has its full jet action. At homogeneous vector order $m$ the total Taylor order on the selected current is
$$
                     46-18-\ell-d-m=28-\ell-d-m .
$$
Consequently the total on this current **plus** $m-1$ is $27-\ell-d\ge2$. In degree zero the total Taylor order on the selected current is the same $27-\ell-d$.

## Selecting the two-form

Take the rank-four open of $D(0)$. Its complement has codimension three, so restriction is injective in degree one by the [support argument](../../isotropy.md#eliminating-one-scalar). The [volume-preserving frame comparison](../marked-scaling.md#point-assertion) applies with the passive factors and frozen jets transformed by the Jacobian. One may take the absolute complex first. An invariant relative one-cocycle exact in the absolute complex has an invariant primitive, since its value on every linear field vanishes.

In the frame with $D$ constant the weight that counts additional Taylor orders is unchanged on the base. For precision, count each component of $D$ with order $a$ as $2a-1$ in the principal weight, each vector of order $m$ as $2m-2$ and every other covariant slot as two. Adding the number $s$ of two-forms gives weight zero on their values. The remaining weight after removing the passive slots is $2(27-\ell-d)$. At stabilizer degree zero the available weight is zero. At degree one the [Hamiltonian and vertical generators](../marked-four-form.md#one-spectator) have orders at most two, giving at most two. Both groups vanish because the required weight is at least four. This excludes contributions in base degree one as well. The local comparison and the codimension bound give a polynomial primitive.

## Straightening a fourth trace

Write $C_4=\iota_Y\Omega$ using the volume $\Omega$. Closedness gives $\operatorname{div}Y=0$, and the action on $Y$ is the vector bracket. In this paragraph freeze all other arguments as linear tensors. For the polynomial jets of the single field $Y$, grade by total Taylor order on $Y$ plus Lie weight $m-1$ for each vector slot of Taylor order $m$. At every weight greater than one the degree-one cohomology of $\mathfrak n$ vanishes. This holds before imposing linear invariance.

Indeed fix the constant $c=Y(0)\ne0$. The formal transformations tangent to the identity preserving the volume act transitively on the higher jets with that value. At order $m\ge1$ the new map is, up to the sign of the bracket,
$$
                   X_{m+1}\longmapsto \partial_c X_{m+1}.
$$
Choose coordinates with $c$ in the fifth direction. Integrate the prescribed homogeneous divergence-free field in that coordinate. The divergence of this primitive is independent of the fifth coordinate. Subtract its integral in the first coordinate from the first component. This gives a divergence-free preimage. The choices are regular on each chart where a specified component of $c$ is nonzero.

The stabilizer at the constant is the algebra of divergence-free fields in four variables and vertical fields with coefficients in those four variables, both starting in order two. Its abelianization has Lie weight one only. For the horizontal part bracket with a quadratic as in the [generation proof](quadratic-presentation.md#highest-two-cochains) in dimension four. For the vertical part the degree-$m$ polynomials are irreducible and the quadratic shear $(z^1)^2\partial_2$ acts nontrivially on $(z^2)^{m-1}$ for $m\ge3$.

Here is the degree-one descent explicitly. Evaluate the cocycle at the constant on stabilizer fields. The value kills brackets, and is therefore zero above weight one. It is zero on the stabilizer at every other jet as well. In fact along an orbit flow the derivative of the value on the transported stabilizer element is the action of that element on the value of the cocycle on the flow generator, which vanishes there. Thus the cocycle gives a well-defined closed one-form on the affine space of the higher jets at fixed $c$. At each weight one can truncate the algebra and the jets beyond that weight. The orbit map has local regular right inverses by the preceding triangular construction. Radial integration from the constant gives a polynomial primitive on each chart, normalized to zero at the constant. The primitives coincide by transitivity. Their coefficients extend across $c=0$ by polynomial normality and codimension five. Project to the given weight, current homogeneity and linear type. This proves the assertion. Apply it at $27-\ell-d\ge2$ when the fourth trace was selected.

## Global sections

Undo the finite filtration by $d$ and then by open spatial degree. In particular the relative first cohomology sheaf of transport is zero. For the zeroth group use the same proof. The selected two-form has no invariant of the required weight in its constant frame. For the fourth trace transitivity implies an invariant is determined by the constant jet, which cannot have positive Taylor weight. The same arguments hold on the multiplicity modules at the roots. This also recovers the [local scalar vanishing](local.md#separated-transport) at eighteen letters.

A global one-cocycle therefore has local invariant primitives. On every overlap their difference is a degree-zero invariant and hence zero. The primitives glue to a global section. No surjectivity of taking sections on a quotient of sheaves is needed. The finite degree and strip bounds can be replayed with the [enumeration](sections.py).
