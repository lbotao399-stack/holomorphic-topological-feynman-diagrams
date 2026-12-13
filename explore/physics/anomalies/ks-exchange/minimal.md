# The scalar descendant and the full flat minimal type-I local equation

The [transverse solution](transverse.md) extends to a formal local action on **all** fields in the flat minimal type-I threefold complex. Momentum conservation is the only relation on the momenta. The vector need not be divergence-free and the scalar descendant can occur arbitrarily many times at different momenta.

The result concerns the translation-invariant holomorphic local obstruction in the stated heat convention. It includes a recursion for local coefficients at every order. It does not establish convergence of the action as a function of the fields or the string coupling, an effective action on curved backgrounds, or a lift to all the extra states of the nonminimal string complex. The calculation uses an ordinary complex simple gauge algebra with the factorized adjoint quartic of [the preceding theorem](transverse.md), in particular the defining trace of $\mathfrak{so}(8)$.

## Fields, grading and normalization

On a threefold the [minimal bound](https://arxiv.org/pdf/1606.00365#page=14) on polyvector rank $k$ and descendant level $l$ is $k+l\le2$. The [type-I parity](https://arxiv.org/pdf/1905.09269#page=28) requires $k+l$ odd. The closed fields left are precisely the primary vector $\mu$ and the first scalar descendant $u_{\rm desc}\phi$. The coordinate superfields $A,\mu,\phi$ have total degrees $1,1,0$ before integration. The holomorphic part of the linear differential on coefficient functions, denoted $d$, has
$$
 d\phi=\operatorname{div}\mu,\qquad d\mu=dA=0.
$$
In momentum coordinates a scalar slot at momentum $k$ is replaced by a vector $u$ at the same momentum with factor $u(k)$. The sign is the odd Leibniz sign counting the odd slots to its left. This convention has $Q(A)=A^2$ on the open classical field, as in [the scalar disk calculation](../../../type-i/descendant-second-disk/README.md). The Dolbeault differential contributes the usual integrated total derivative because all vertices are holomorphic differential polynomials. By [the closed bracket (28)](https://arxiv.org/pdf/1905.09269#page=11) only $A$ and $\mu$ propagate. Every contracted vector is transverse even though external vectors are unrestricted.

Integration removes degree three. An action vertex therefore has three odd slots and any number of even scalar slots. A local anomaly has four odd slots and any number of scalars. We keep all slots polarized. Scalar labels commute, the odd labels alternate together, and the action divides the corresponding tensors by their field factorials. Use $N=1/(8\pi^3)$ and $a,C_A$ as [before](transverse.md). We choose the first-disk field scale
$$
 H=\frac12,\qquad \rho=8aN,\qquad B=1/\rho,\qquad
 T=-\frac{NH C_A}{12\rho}.
$$
For $\mathfrak{so}(8)$ this gives $\rho=N/2$, $B=2/N$, $T=-1/2$. These constants refer to polarized kernels. In particular the coefficient $1/2$ of the disk in $(\mu,A,A)$ order yields the open derivative with the sign from passing the odd $\mu$, and the free divergence correction is retained. The scalar coupling at first order below is $\phi\operatorname{tr}(A^3)/6$ in the matrix action, as in the [repository simplex normalization](../../../type-i/descendant-second-disk/README.md#original-fields-and-first-disk). The raw scalar coefficient $1/3$ in the introductory formula of Costello–Li is a different normalization. We use the descendant coordinates of equations (32)–(33) of [their later treatment](https://arxiv.org/pdf/1905.09269#page=12).

## Recursion with the full momentum polynomial

At scalar multiplicity zero extend the transverse vertices literally, using the normalized alternation of $u(l)v(r)w(k)$ for the correcting sphere. On three vector waves of momenta $k,l,r$ this is
$$
 \frac12\big(u(l)v(r)w(k)-u(r)v(k)w(l)\big).
$$
On the conserved transverse locus it is the original tensor. A choice of off-shell extension is part of the construction. Higher scalar coefficients can depend on this choice.

For an action $I$ denote its sum over connected tight graphs by $F(I)$ with exactly the edge factors, symmetry divisors and signs of [the transverse calculation](transverse.md). Include all ordered distributions of external scalar labels. Define $D_I P$ by the corresponding rooted graph sum with a distinguished insertion $P$ at the last vertex and all ordinary vertices from $I$. The insertion has four odd slots and the outer edge pairs are removed in forward tail-head order. Each power of the string coupling in these sums has only finitely many terms at any fixed number of scalar slots, by the degree count below. The local equation is
$$
 E=dI+F(I)=0 .
$$

The consistency identity is $(d+D_I)E=0$. Two signs matter.

1. The same Stokes proof gives $D_I F(I)=0$. The ordered resistance cubes, determinants, and odd-slot permutations count only the propagating cubic flags. Scalar flags change the source at their vertices and can occur in any vertex polynomial. They have no kernel to contract and are even. Partitioning their fixed labels between the inside and outside produces exactly the assignments in the two successive operations. The momentum in an inner vertex contains all the assigned spectator momenta. Even when the outside colour tensor is entangled between multiple spokes, the product of the closed pairings lands in the tensor product of their transverse planes. A zero-momentum closed spoke gives zero. An integrated momentum identity thus remains valid at the insertion.
2. The identity $dF(I)=-D_I(dI)$ holds before integration over lengths. No incoming line can bind the new vector in $dI$, since the factor at that slot is its own divergence. Replacing a scalar by a vector at the same momentum leaves the vertex source unchanged. The odd differentiation crosses an even pair for each edge operation. In an ordered list of $V=2L+2$ ordinary cubic words it reaches word $i$ with sign $(-1)^{i-1}$, counting from one. The differentiated word is even, so it moves to the end without a word sign. Changing its vertex position to the final ground contributes $(-1)^{V-i}$ from the oriented kernel. Their product is $-1$, independent of $i,L$. The sum over differentiated vertices turns $1/V!$ into $1/(V-1)!$. This is exactly the rooted divisor, with no leftover factor.

Together with $d^2=0$ this proves the identity. In particular it uses no quantum nilpotency assumption.

Suppose all scalar multiplicities below $s$ of the equation have been solved. Retain the constructed action through $s$ scalar slots. The unsolved coefficient $E_s$ is the part of $F(I)$ with $s$ scalars. If $s>0$, then $d E_s=0$ by consistency at $s-1$, because $D_I$ cannot remove a scalar. At $s=0$ the transverse theorem gives precisely the needed vanishing of $E_0$ on all transverse inputs. Apply the [polynomial exactness argument](koszul.md) to the closed labels at fixed ordered momenta modulo total momentum conservation. It gives a local polynomial $I_{s+1}$ with
$$
 dI_{s+1}=-E_s.
$$
Indeed for $s>0$ the complex has no cohomology at positive scalar multiplicity. At $s=0$ its kernel of restriction to transverse vectors is the image from one scalar. With no closed labels the required cochain was already zero. The primitive adds one scalar and removes one vector. It cannot affect lower equations since no scalar is contracted. This proves the recursion for every $s$.

### Grading, finite computation and cyclicity

At power $\lambda^r$ the number of holomorphic derivatives of an invariant action or obstruction with $s$ scalars and $m$ vector slots is
$$
 3(r+1)-3s-2m .
$$
This follows either from [the string scaling](https://arxiv.org/pdf/1905.09269#page=25) or by adding vertex degrees, the geometric $3L$ and one divergence per closed edge. The recursion preserves the grading. Replacing a scalar by a vector adds one derivative, so the primitive can be taken one degree lower. For the three possible cubic types, gauge, disk and sphere, the vertex exponent is respectively $s-1+j$, $s+j$ or $s+1+j$ with $j\ge0$. If $J$ is the sum of these extra orders, the string order of a connected anomaly with $s$ external scalars and $m$ external vectors is
$$
 n=L+(d_0+v_0+m)/2+s+J
$$
where $d_0,v_0$ count disks and spheres. This bounds both the loop count and the orders of vertices to be used. In particular the coefficient at any fixed order can be produced by a finite sequence of polynomial operations and the prescribed projective integrals.

At fixed arity and degree one can solve the displayed linear equation together with all colour, exterior, scalar permutation and $SL_3$ covariance identities. Exactness on these invariant spaces follows from complete reducibility for the complex reductive groups and the finite label groups. No nonlocal inverse momentum is involved. The action retains the full gauge automorphism group. Three gauge slots consequently carry the antisymmetric cubic times a symmetric momentum coefficient, two carry the metric times an antisymmetric one, and a single gauge slot is excluded. In matrix form these are cyclic traces. For skew gauge matrices, reversal of a three-letter trace changes its sign, as does the exterior reversal, and a two-letter trace is symmetric with the two-slot antisymmetry in the momentum coefficient. Thus the orthogonal reversal constraint is preserved. Permutation identities on the closed slots give the corresponding graded-symmetric action. The local primitives need not be unique.

## Explicit leading interactions for every scalar multiplicity

Write $z=\lambda\phi$ and use the following formal functions for the three leading polarized tensors, before extracting the scalar labels.
$$
 f(z)=(1-z)^{-1/2},\qquad g(z)=\frac{1}{2(1-z)},\qquad
 b(z)=\frac{1}{\rho(1-z)} .
$$
They multiply respectively
$$
 \lambda^{-1}\kappa(X,[Y,Z]),\qquad
 u(q-p)\kappa(X,Y),\qquad
 \lambda\det(u,v,w).
$$
Thus $f^{(s)}(0)=(2s-1)!!/2^s$, $g^{(s)}(0)=s!/2$, $b^{(s)}(0)=s!/\rho$, with the empty product equal to one. The sphere factorial is the genus-zero multinomial in (33). The gauge term at one scalar reproduces the scalar first disk. At two scalars the polarized gauge coefficient is $3/4$. At one scalar and one vector the Hamiltonian open derivative is $-u(p_1)-u(q_{\rm scalar})/2-u(k)/2$ after removing the scalar coefficient. These agree with [the two scalar and mixed second disks](../../../type-i/descendant-second-disk/README.md#zero-arity-scalar-pairs-and-the-earlier-first-descendant).

Here is a verification allowing every scalar to move. The derivative-free four-gauge tree with an arbitrary distribution of scalars is Jacobi times $f^2$. For one external vector $u$ at $k$, assign scalar momenta with sums $Q_f,Q_g$ to the gauge and disk vertices. Summing the three choices of the gauge label on the disk gives
$$
 -u(k)+2u(Q_f)-u(Q_g)
$$
times the product of the vertex coefficients and the gauge cubic. In fact the disk at a gauge label of momentum $p$ gives $u(-k-Q_g-2p)$, and the sum of the three gauge momenta is $-k-Q_f-Q_g$. For each scalar label assigned to a specified end the corresponding weight is obtained by differentiating that end's coefficient. The term without scalar derivatives cancels against the linear differential by $f'=fg$, and the scalar-momentum coefficient vanishes by $2f'g=fg'$.

For two external vectors $u,v$ at $k,l$ and two gauge waves at $p,q$ set $h=q-p$ and $\Omega=u(p)v(q)-u(q)v(p)$. For the two open sewings use the scalar sums $Q_1,Q_2$ at the disks. The combined momentum factor after extracting the metric is
$$
 -4\Omega-2\big(u(k+Q_1)v(h)-v(l+Q_2)u(h)\big).
$$
For a sphere sewn to a disk with scalar sum $Q_g$ on the disk, the corresponding factor is
$$
 2\Omega+u(Q_g)v(h)-v(Q_g)u(h).
$$
Multiply the first expression by its two disk weights, the second by $\rho$ and its sphere and disk weights, and sum assignments. The identities $\rho b=2g$ and $g'=2g^2$ cancel the scalar-momentum terms, the $\Omega$ terms and the variation $g'[u(k)v(h)-v(l)u(h)]$.

For four vectors the two sphere weights are identical. The closed current sees the mean scalar momentum on the first sphere, half the total $Q$. Hence the current in each of the three trees equals the sum of the two shifted momenta $p_i+Q/4$ and $p_j+Q/4$ after averaging. At balanced momenta the sum of the three sphere trees with coefficients removed equals
$$
 -\sum_{i=0}^3(-1)^i u_i(p_i)
       \det(u_0,\ldots,\widehat u_i,\ldots,u_3).
$$
This follows by expanding the two alternating sphere tensors against the edge determinant. The hat means omission. The common shift makes no change by linear dependence of four vectors in dimension three. Thus $b'=\rho b^2$ gives the required cancellation. These tree identities solve all leading equations for the displayed action coefficients, since the order count puts every other contribution to the corresponding one-, two- and four-vector equations at higher order.

### One-loop cancellation at every scalar multiplicity

In the gauge box, each external momentum is now $p_i+Q_i$, with $Q_i$ the sum of scalar momenta on that vertex. In the fully distributed scalar coefficient the four vertices have identical weights from $f$. Every determinant term involving two or more of the $Q_i$ cancels by permutation symmetry of the assignments against antisymmetry of the determinant. The average of $Q_i$ is $Q/4$. Hence the answer equals the original box at the balanced momenta $p_i+Q/4$, times the corresponding derivative of $f^4$. This holds separately for each order of the four gauge labels. On the two-disk tree the gauge momentum differences are unchanged by the common shift, and the current sees the mean $Q/2$ on either disk. Its scalar multiplier is the corresponding derivative of $g^2$. Since $g^2=H^2 f^4$, the same one-loop calibration cancels the two answers for every ordered choice of scalar momenta.

## A local quantum coefficient away from transverse inputs

Keep one scalar at momentum $h$, a vector $u$ at $k$, and two gauge waves at $p,q$. At power $\lambda^2$ a valid correction to the polarized action is
$$
 -\frac{NH^2 C_A}{12}\,\det(h,k,p)\,u(h)\,\kappa(X,Y).
$$
It is antisymmetric in the two open slots by conservation. To check the recursion, take two unrestricted vectors $u,v$ at $k,l$ and two gauge waves at $p,q$ with no spectator. Write $D=\det(k,l,p)$. In units $NH^2 C_A\kappa(X,Y)$ the order-three box and corrected sphere tree are respectively
$$
 -\frac{D}{6}u(l)v(k),\qquad
 \frac{D}{12}\big(2u(l)v(k)+u(l)v(l)+u(k)v(k)\big).
$$
For the box use the full disk factor $-2u(y_{\rm in})-u(k)$ before the simplex average, and likewise at the other vector. The sphere uses the alternated extension above. The sum is cancelled exactly by the two placements of the scalar variation of the displayed correction. The two divergence terms would be invisible in a transverse test.

[The exact replay](minimal.py) keeps the independent momentum coefficients for zero through six moving scalar labels, including every distribution on the tree and box, and all nine entries of the unrestricted vector pair at the quantum step. [Receipt](minimal.json). Run `python3 minimal.py` with NumPy for this check.
