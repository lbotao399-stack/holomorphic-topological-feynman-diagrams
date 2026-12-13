# Exact three-form response on a finite metric deformation

Use the bosonic eight-derivative action convention of
[Haupt, Lukas and Stelle, equations (2.9)–(2.11)](https://arxiv.org/pdf/0810.2685#page=8).
The parameter $\beta$ here is the physical expansion parameter, distinct
from the scalar field in the twisted theory. The specified term is
$$
 -\frac{(2\pi)^4\beta}{2\kappa_{11}^2}\int C\wedge X_8,\qquad
 X_8=\frac{\operatorname{tr}R^4-(\operatorname{tr}R^2)^2/4}{192(2\pi)^4}.
$$
The trace is on the eleven-dimensional tangent bundle. Allow any other
homogeneous bosonic density built polynomially from the metric, its
curvature, $G=dC$ and covariant derivatives, contracting with the metric
and the volume tensor. This fixes the explicit Chern–Simons sector.
Work modulo boundaries, or take compactly supported variations.

**Theorem.** The above term gives the entire first derivative in $C$ at
$C=0$ for this class of actions. Take complexified metric jets in the
coordinates $z^i,y_i=\bar z_i,t$, $1\le i\le5$, with symmetric product
understood for the metric. Use
$$
 g=2\,dz^i dy_i+2h^{ij}dy_i dy_j+dt^2,\qquad
 h^{ij}=h^{ji},\qquad \partial_i h^{ij}=0,\qquad
 C=\gamma_{ij}\,dz^i\wedge dy_j\wedge dt,
$$
where $\partial_i$ means differentiation in $z^i$. All coefficients may
depend on all eleven coordinates. Define the matrix of two-forms
$$
 B^i{}_j=\partial_a\partial_j h^{ib}\,dz^a\wedge dy_b.
$$
Write $e_4(B)$ for the fourth coefficient of $\det(1+sB)$ in $s$.
Then the first derivative evaluated on this $C$ is
$$
 \boxed{\frac{\beta}{48\kappa_{11}^2}\int C\wedge e_4(B).}
$$
This is exact for finite $h$. It gives the one-potential term of the
[flat curvature vertex](../README.md#the-flat-fourth-chern-form)
with $X^i=-h^{ij}dy_j$. No field equation on the metric is imposed.

## Why the covariant completion cannot change this answer

Only terms linear in $G$ can contribute. After covariant integration
by parts they pair $G$ with a natural metric seven-form of derivative
degree seven. For $s$ curvature factors there must be $7-2s$ covariant
derivatives. The total initial rank is $7+2s$. An odd number of
eleven-index volume tensors would have the wrong parity, and pairs
reduce to metric contractions. Thus every free index of the seven-form
comes from a curvature or a derivative.

A Riemann tensor supplies at most two of the alternating indices by
algebraic Bianchi. Reaching seven therefore takes both from every
curvature and **all** derivative indices. If the two indices belong to
different skew pairs, use
$R_{a i b j}-R_{b i a j}=R_{a b i j}$ under alternation. There is at
least one derivative. Expand by Leibniz and choose an innermost
derivative on a curvature factor. It alternates with the two indices
of that skew pair and kills the term by differential Bianchi. No
commutation of covariant derivatives has been used. With no curvature
all derivatives of the metric and volume vanish. This proves the first
assertion even away from the displayed metric family.

## Parallel null bundle

The matrix of $g$ has inverse
$$
 \begin{pmatrix}-2h&I&0\\ I&0&0\\0&0&1\end{pmatrix}.
$$
Use the Levi-Civita formula. In the coordinate basis the two needed
columns of the connection are
$$
 \nabla\partial_j=(\partial_jh^{ib})dy_b\otimes\partial_i,
 \qquad
 \nabla\partial_t=(\partial_th^{ib})dy_b\otimes\partial_i .
$$
Consequently the five-dimensional null span of the $\partial_j$ is
parallel. Its orthogonal complement adds the real direction, with
trivial connection on the quotient. The remaining quotient is dual to
the null span by metric compatibility. In this filtration the three
diagonal curvature blocks are $W,0,-W^{\mathsf T}$, where
$$
 A^i{}_j=\partial_j h^{ib}dy_b,\qquad W=dA+A\wedge A .
$$
Thus $\operatorname{tr}R^{2j}=2\operatorname{tr}W^{2j}$ for $j=1,2$.
Divergence freedom makes $W$ trace free. Every factor of $W$ has
at least one $dy$. In $C\wedge X_8$ there is no room for another
$dt$ or for a factor with two $dy$'s. Exactly $B$ survives in each
of the four factors, with no quadratic connection term. Newton's
identity now gives
$$
 C\wedge X_8
 =C\wedge\frac{2\operatorname{tr}B^4-(\operatorname{tr}B^2)^2}
                    {192(2\pi)^4}
 =-\frac{C\wedge e_4(B)}{24(2\pi)^4}.
$$
In particular the two topological traces enter with their original
relative sign.

## Normalization on conserving waves

Use the orientation $dz^1\cdots dz^5\,dy_1\cdots dy_5\,dt$.
For each metric wave take $h^{ij}=u^iu^j\exp(p\cdot z)$ with
$p(u)=0$. For four such waves take the three-form at momentum
$-\sum_a p_a$, with one holomorphic covector $c$ and one antiholomorphic
factor $v^jdy_j$. The polarized coefficient of $C\wedge e_4(B)$ is
$$
 \det(c,p_1,p_2,p_3,p_4)\,
 \det(v,u_1,u_2,u_3,u_4)\,
 \det\big(p_a(u_b)\big)_{a,b=1}^4 .
$$
Indeed the mixed curvature matrices have rank one. Cauchy–Binet
gives the last determinant and the wedge gives the first two.
The ten crossings of holomorphic and antiholomorphic factors give
positive sign. There is no extra $4!$.

Take $p_a=e^a$, $c=e^5$, $v=e_5$, and let the $u_a$ permute the
first four basis vectors as indicated. The two trace columns include
the same three-form and are polarized before reading the volume.

| Permutation | $\operatorname{tr}R^4$ | $(\operatorname{tr}R^2)^2$ | $e_4(B)$ |
|---|---:|---:|---:|
| $(12)(34)$ | 0 | 32 | 1 |
| $(1234)$ | $-8$ | 0 | 1 |

This separates the two trace structures on genuine symmetric metric
inputs. The coefficient at total momentum zero cannot be a total
derivative of a translation-invariant polynomial.

The [direct check](curvature.py) uses derivatives of the full metric
and its inverse, with no null-block reduction. It tests torsion, metric
compatibility and curvature skew symmetry. Multiplying the resulting
eleven-by-eleven curvature matrices in the exterior algebra gives both
traces for all 25 potential components. The [200 comparisons](curvature.json)
include three twelve-wave tests with nonzero metric, first derivatives,
and antiholomorphic and real jets, each repeated with just its holomorphic
Hessian. The values agree with the determinant expression. See the
[independent proof and antifield test](../../../../notes/reviews/2026-12-13-walker.md).

~~~sh
python -B curvature.py | cmp - curvature.json
~~~

## What the physical normalization tests

With the tree prefactor removed, the coefficient on either unit input
is $\beta/24$. Cubing the physical relation
$\beta=(2\pi)^{-2}(\kappa_{11}^2/(2\pi^2))^{2/3}$ gives
$\beta^3=\kappa_{11}^4/(256\pi^{10})$. Thus a cubic obstruction in
the eight-derivative parameter has the same coupling power as two loops.
For a preliminary comparison, **if** the transferred coefficient remains $\beta/24$,
the loop parameter is $2\kappa_{11}^2$, and the bracket uses the
[detector normalization](../../collaboration/current_complex/README.md#nonzero-integrated-order-g-obstruction-on-the-three-plus-six-cycle),
the value needed to offset the detector would be
$$
 \frac{63g(2\kappa_{11}^2)^2}{256\pi^{10}(\beta/24)^3}
 =3\,483\,648\,g .
$$
This is a matching condition. It gives no value for the actual
higher obstruction. In particular the response on the physical
bosonic slice alone cannot substitute for the interacting transfer
in the [component classification](../even-weights/engineering.md).
Antifield terms can obey both gradings, as shown in the independent
test. The metric calculation does not fix their contribution.

The [comparison of both physical terms](calibration.md) restores the
phase and derives the ratio without identifying the loop parameter
separately. A [direct calculation of the bracket](../third-order/README.md)
supplies the other side of the comparison.
