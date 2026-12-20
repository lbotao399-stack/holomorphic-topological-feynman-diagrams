# Simultaneous bulk quantization at the two commutative ends

The [mixed-cubic induction](../../../deepen/o3/higher_orders/center_classes.md)
uses division by the mixed coefficient. In the two-parameter
problem this coefficient can vanish. We prove here that the
division removes a factor already present in the graph sum,
and that another such factor remains.

Use the flat heat theory with defining trace, $K$ colours and
the [first cubic](../../five-d-cs-costello/costello_branch.tex)
$$
 J_1=\alpha\pi^*D_{\mathfrak{sl}}+\frac eK M_1+\frac e{K^2}S_0,\qquad
 \alpha^2=\frac{e^2}4+\frac{K^2\hbar^2}{256\pi^4}.                  \tag{1}
$$
Here $\pi$ projects to traceless matrices. The tensor on three
matrices is [(3) of the line calculation](coproduct.md), times
the determinant of two conserved incoming momenta.
In the formal trace sector the unique compatible cubic sequence
with (1) is homogeneous polynomial of parameter degree $d$ in
bidegree $(d,d)$ on this quadratic surface. No negative powers
of $e$ occur. More precisely the coefficient of any given
nonzero colour tensor at that degree lies in

| external colours | allowed $d$ | coefficient space |
|---|---|---|
| all traceless | even | $\mathbb C[e^2,\hbar^2]$ |
| all traceless | odd | $\alpha\,\mathbb C[e^2,\hbar^2]$ |
| one or three scalar | odd | $e\,\mathbb C[e^2,\hbar^2]$ |

Only the homogeneous piece indicated is used. Rank dependence
uses finite Laurent polynomials in $K$. The complete cochain
identities specialize to every positive integer $K$. Uniqueness
is asserted before specialization. This is a formal power series
in homogeneous degrees, with no convergence assertion as $d$ grows.

## Proof

Work over the polynomial coefficient ring in (1), a domain since
$e^2+K^2\hbar^2/(64\pi^4)$ has two distinct linear factors.
Local heat propagation and the signed consistency identity are
those of the [bulk calculation](../../../notes/5d-cs-all-orders/sections/all_orders.tex).
Each $l$-loop contact contributes $\hbar^l$, and only even $l$
survive. Its determinant weight $l$ adds to the sum of the
inserted weights. Thus the recursion is homogeneous and uses
only even explicit loop powers.

The [two-loop identity](../../five-d-cs-costello/costello_branch.tex)
gives (1) and
$$
 J_2=\left(\frac{e^2}8+
       \frac{(3K^2+10)\hbar^2}{1280\pi^4}\right)[p_0p_1]^2
                    \operatorname{tr}(X_0[X_1,X_2]).
$$
Use the [classical cohomology by scalar arity](../../../deepen/o3/higher_orders/center_classes.md)
at every subsequent weight $d\ge3$. Below that weight suppose
every interaction meeting a scalar leg is divisible by $e$.
At an even weight initially set the free three-scalar coefficient
of the preceding odd cubic to zero.

In a connected contact on two scalar and two traceless external
legs, two distinct vertices must meet scalar legs. If the
external scalar legs are on different vertices, this is immediate.
If they are on one vertex, that vertex must have three scalar
legs. Its third leg is internal and attaches to a scalar flag on
a different vertex by orthogonality. Self-edges vanish. The same
argument applies to a tree bracket. Thus **the whole two-scalar
component is divisible by $e^2$**. This reasoning uses the full
matrix propagator split into traceless and scalar projections.

At even $d$ this component has just the cohomology line with
momentum factor $[p_0p_1][p_2p_3]^{d-1}$ on the two traceless and
two scalar inputs, respectively. There is no three-cochain with
two scalar inputs. The correction at $d-1$ in the three-scalar
tensor $[p_0p_1]^{d-1}S_0$ changes the coefficient on that line
by $K(e/K)=e$ times its scalar coefficient. Divide the negative
error by $e$. The result is polynomial, homogeneous of degree
$d-1$ and still divisible by $e$. It does not affect the earlier
equations. At odd $d$ the two-scalar obstruction group is zero.

The remaining noncentral components are exact. Use the constant
linear right inverses on the image of the classical differential,
separately at each scalar arity. This differential inserts only
a traceless commutator. In particular the one-scalar primitive
retains a factor $e$ from its external vertex. A possible
four-scalar residual $F$ has $e[p_0p_1]F=0$ by the
[commuting-matrix test](../../../deepen/o3/higher_orders/center_classes.md#all-higher-orders-with-a-mixed-cubic)
at the next order. This is an identity in a domain. Splitting
a nonzero total momentum into two with nonzero determinant gives
$F=0$ identically. The induction takes at most one extra weight
to determine the last free cubic. It uses no inverse in $e$
after the cancellation just proved.

The involution negating the scalar field changes $e$ to $-e$
at fixed $\alpha$. Negative transpose on the traceless fields
alone changes $\alpha$ to $-\alpha$ at fixed $e$. Both preserve
the kinetic pairing. The only odd traceless tensor changes sign
under the second involution. Applying uniqueness and reducing
$\alpha^2$ by (1) proves the table. For example the two-loop
coefficient alone has a pole if one solves for $\alpha$ as a series
at fixed nonzero $e$. That [Laurent expansion](../../../deepen/moyal/)
is consistent with polynomial regularity in (1).

The [order-four graph calculation](projection.md) fixes the
remaining scalar coefficient of the third cubic in this basis.

At $e=0$ the scalar theory is free and
$\alpha=\pm K\hbar/(16\pi^2)$. At $\hbar=0$ the root
$\alpha=e/2$ is the classical Moyal action by its associativity
and uniqueness. These specializations use the same polynomial
identities as the [ordered line basis](regular.md).
