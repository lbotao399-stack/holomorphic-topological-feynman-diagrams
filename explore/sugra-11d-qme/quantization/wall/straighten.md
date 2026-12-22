# Quadratic shears on the wall

Let $q$ scalar slots have positive jet order, with $5n$ holomorphic derivatives in total, $n\ge2$. Divide out the five total derivatives. Assume the resulting functional is invariant under simultaneous transport of the scalars by all divergence-free vector fields. It may have coefficients in any fixed space on which transport acts trivially. Write $\lambda$ for an ordinary colour shape. With odd gauge letters its kinematic shape is $\lambda^\top$.

For **every** partition $\nu$ obtained by removing one corner of $\lambda^\top$, let $a=(\nu_1,\ldots,\nu_4)$ padded by zeros, $m=q-1-|a|$, and
$$
 \sigma=(n-a_4,n-a_3,n-a_2,n-a_1).
$$
A necessary condition is
$$
 \boxed{\quad a_1\le n,\qquad
        \sum_{j=1}^4\min(2,\sigma_j)\le m-1 .\quad}
$$
Equivalently every corner removal of the colour partition has at most $n$ rows and at most $q-10$ boxes in its first $n-2$ rows and first four columns together, counting only their intersection.

## From an integral to four coordinates

Polarize and integrate by parts off the last labelled scalar. This is injective on integrated symbols. In momenta it substitutes minus the sum of the first $q-1$ momenta for the last one. With positive jets the injection into unrestricted integrated symbols follows from the translation syzygy bound at weight $5n>5$. The other slots still have positive jet order. Moving the transport of the arbitrary last test scalar by parts proves pointwise covariance of its coefficient, since the transporting vector has zero divergence. This infinitesimal identity integrates on finite jets. The linear group is the connected determinant-one group and the higher formal transformations tangent to the identity are generated jet by jet by divergence-free fields.

The injection commutes with permutations of the other $q-1$ slots. A nonzero irreducible kinematic copy therefore retains every summand of its restriction, giving all the stated corner removals by branching. For one such $\nu$ take a highest-weight polynomial in scalar functions of multiplicities $\nu_i$, by polarization and Schur–Weyl duality. For the first four functions their change-of-label representation has highest weight $a$. Polarize the remaining functions into $m$ single slots.

On the dense set of jets where the first four gradients are independent, use these functions as four coordinates $x_1,\ldots,x_4$. Their values at the point can be subtracted by positivity. Unused coordinates can be supplied freely. Complete to a unit-volume chart by integrating the volume coefficient in one transverse variable to get $z$. Thus restriction to these four coordinate functions detects the polynomial. Each of their $|a|$ entries now contributes exactly one derivative.

## Horizontal shape

Evaluate the remaining scalar slots on exponentials with horizontal momenta $u_i$ in four directions and vertical momenta $v_i$ in the $z$ direction, $1\le i\le m$. Write $P(u,v)$ for the resulting polynomial at zero. Under $x\mapsto s x,\ z\mapsto s^{-4}z$, a term of vertical degree $k$ acquires $s^{5n-5k}$. Hence $k=n$ and $m>0$.

For an invertible four by four matrix $C$, let $P_C$ denote the same operation with first four functions $Cx$. Pullback by $(x,z)\mapsto(Cx,(\det C)^{-1}z)$ gives
$$
 P_C(u,v)=(\det C)^n P(C^{-\mathsf T}u,v).
$$
The left side uses the label representation of shape $a$ in $C$. On the right a horizontal polynomial representation is dualized and twisted by the $n$th determinant power. Consequently the required horizontal shape is precisely $\sigma$, which must be polynomial. In particular $a_1\le n$.

## Linear and quadratic shears

The transformations $z\mapsto z+h(x)$ preserve the chart volume and fix the first four functions. Differentiating at the identity for $h=x_j$ and $h=x_jx_k$ gives
$$
 \sum_{i=1}^m v_i\,\partial_{u_{ij}}P=0,\qquad
 \sum_{i=1}^m v_i\,\partial_{u_{ij}}\partial_{u_{ik}}P=0 .
$$
Indeed multiplication of the exponential in slot $i$ by $x_j$ is momentum differentiation in that slot. Here $u_{ij}$ is the $j$th horizontal momentum component of slot $i$.

Work over generic $v$. The first identities put all slot indices of the horizontal coefficient tensor in
$$
 E=\{c\in\mathbb C^m:\ \textstyle\sum_i v_i c_i=0\}.
$$
The second identities make every pairwise contraction vanish under the symmetric form $\sum_i v_i c_i d_i$. This form is nondegenerate on $E$ whenever $(\prod_i v_i)(\sum_i v_i)\ne0$. These statements follow also by polarizing each horizontal degree separately. Symmetry in the simultaneous slot and horizontal tensor factors makes the slot shape equal to the horizontal shape $\sigma$.

Let $r,s$ be the first two column heights of that shape, with missing heights zero. Antisymmetrize those columns of a nonzero Young component, freezing the other indices. This would give a nonzero element of $\Lambda^r E\otimes\Lambda^s E$ killed by the cross-contraction. In $\Lambda(E\oplus E)$ this contraction is the symplectic lowering operator obtained by pairing the two copies through the form on $E$. In an orthonormal basis its commutator with wedging by the sum of the paired basis wedges acts on degree $d$ by $\dim E-d$. The finite-dimensional $\mathfrak{sl}_2$ decomposition thus forces every vector killed by contraction to have degree at most $\dim E$. Hence $r+s\le m-1$, as claimed. Vanishing for generic $v$ is polynomial vanishing.

## Consequences

The [enumeration](straighten.py) and [output](straighten.log) give the following possible ordinary colour shapes at $n=6$.
$$
\begin{aligned}
 q=16:\ & (16),(15,1),(14,2),(14,1,1),\\
 q=17:\ & (17),(16,1),(15,2),(15,1,1),(14,3),(14,2,1),
             (14,1,1,1),(13,1^4),(12,1^5).
\end{aligned}
$$
In particular $(8,4,4)$ at sixteen and $(7,5,5)$ at seventeen are excluded. At eighteen slots the test leaves twenty shapes for $n=6$ and nineteen for $n=7$. This test applies to a strictly transport-invariant coefficient in a quotient by a **colour** subspace whenever transport commutes with the projection. Invariance only up to a gauge boundary requires a separate argument before applying the test.
