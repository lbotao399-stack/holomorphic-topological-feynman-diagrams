# The complete first transverse derivative of the Ward equation

Take the [strict positive](../../curvature-coupling/fourth-order/STRONG.md) eleven-input difference of two lifts of the same four-plane scalar, or the twelve-input residual after subtracting one lift. Denote either by $Z$. It obeys the ten constant two-form equations and vanishes on rank at most four.

For the eleven-input difference, its **entire first transverse derivative** is determined by the response with six tangent vectors and five ordinary potentials. For the twelve-input residual the determining tests use seven tangent vectors and five ordinary potentials. The horizontal momenta are unrestricted in these tests. Each response is exactly linear in the fifth components of the momenta.

In particular, after solving this last family, every freely polarized polynomial coefficient of the remainder belongs to the **square** of the ideal of maximal momentum minors. The marked two-loop contact is already in this square. This reduces the first transverse equation to tree sewings. Its solvability and the equations of higher transverse order are separate questions.

## Exterior variables

Split the covectors as $H^*\oplus\mathbb C e$, with $H$ of dimension four, $e=e^4$, and use balanced momenta $p_i=q_i+t h_i e$. Write $W_i=\ker(q_i:H\to\mathbb C)$. At each generic $q_i$ choose $n_i\in H$ with $q_i(n_i)=1$. The transverse basis at $p_i$ consists of $(e_4)-t h_i n_i$ and three basis vectors of $W_i$. Their duals modulo $p_i$ are $e$ and three horizontal covectors vanishing on $n_i$.

Use the exterior identification in [equation (2) of the fixed-current Pfaffian calculation](../../curvature-coupling/third-order/constant-forms/pointwise.md). Its volume factor at this leg is independent of $t$, since it contains $p_i\wedge e$. The anticommuting variables are the coordinates of $\xi_i\in W_i$. The local degrees on the four types of basis tests are

| Test | ordinary potential $e$ | tangent vector | horizontal potential | corrected normal vector |
|---|---:|---:|---:|---:|
| Exterior degree | 0 | 1 | 2 | 3 |

Let $w$ count all potentials, $r$ horizontal potentials and $s$ corrected normal vectors. At $n$ inputs write $b=4$ for $n=11$, $b=5$ for $n=12$. The determinant exponent is $(n-b+w)/2$. Under the change of covectors $e\mapsto te$ the $w-r$ ordinary potentials each acquire $t$ and the $s$ corrected normal vectors each acquire $t^{-1}$ relative to the moving tests. Hence exterior degree $d=n-w+2r+2s$ has $t$-degree
$$
 \frac{n-b+w}{2}-(w-r)+s=\frac{d-b}{2}.
$$
As $Z(0)=0$, the coefficient $Z_1$ of $t$ has degree $b+2$ and obeys the constant-form equations specialized at $t=0$.

On $U=\bigoplus_i W_i$ let $S:U\to H$ be summation. The four constant forms $e\wedge a$ act on exterior polynomials by multiplication by $a(S\xi)$. The six horizontal two-forms act by contraction with $(Bq_i)_i$ for all bivectors $B\in\Lambda^2 H$, by the coefficient formula $c(Bq_i)=[c\wedge f\wedge q_i\wedge e]$ for horizontal $f$. These vectors lie in $\ker S$ by conservation. Since the generic $q_i$ span $H^*$, their space has dimension six. Let
$$
 K_q=\ker S\big/\{(Bq_i)_i:B\in\Lambda^2 H\},\qquad
 \dim K_q=3n-10 .
$$
For the horizontal volume form $\Omega$ put $\delta=S^*\Omega$. Multiplication by the four independent rows of $S$ kills exactly the exterior multiples of $\delta$. Their remaining factor is unique upon restriction to $\ker S$. The six contractions then force it to descend to $K_q$. Thus
$$
 Z_1=\delta\wedge P(q,h),\qquad
 P(q,h)\in\Lambda^{b-2}K_q^*.
$$
Here any extension of the form from $\ker S$ gives the same product. It is linear in the balanced list $h$ and zero if $h_i=q_i(v)$ for one $v\in H$, because the whole momentum list then stays on a four-plane. At fixed generic $q$ there are therefore at most $n-5$ independent charge directions. This is a description of the leading coefficient of an existing Ward symbol. Constructing a polynomial lift with the derivative bounds from an arbitrary such form is a further problem.

## Detection by distinct tangent slots

Use $4+k$ distinct positions with a single tangent vector in each and ordinary potentials elsewhere, where $k=b-2$. Suppose the $4+k$ chosen vectors span $H$. Their linear relations have dimension $k$. Regard each relation as a vector in $\ker S$ by multiplying the chosen vectors by the corresponding relation coefficients. The evaluation of $\delta\wedge P$ on these tests is a nonzero scalar times $P$ on the images of a basis of the relations in $K_q$. Indeed, change the basis in the $4+k$ designated lines to the relations and four lifts of a basis of $H$. Only one term survives in the exterior product.

The [integer replay](normal.cpp) uses one conserved specialization modulo $127$ in each arity. Eliminate the last horizontal coordinate in each $W_i$, and append to the four rows of $S$ a basis of the annihilator of the six shifts, skipping dependent rows. The appended rows represent coordinates on $K_q$. Each test row consists of all ordered $k$-rowed minors of the relation coordinates. The resulting square matrices have

| $n$ | $k$ | $\dim K_q$ | size | determinant modulo $127$ |
|---:|---:|---:|---:|---:|
| 11 | 2 | 23 | 253 | 117 |
| 12 | 3 | 26 | 2600 | 105 |

All denominators used at these points are invertible in the field. Thus the minors are nonzero over the rationals and generically. For fixed $h$ this recovers $P$ completely. Vanishing of the tests implies vanishing of the full derivative for generic $q$, hence everywhere after using free vector and potential tests.

## The differential on the first derivative

Let $P$ be the first derivative factor of an eleven-input difference. Write $\Delta_{ij}=q_i(\xi_j)+q_j(\xi_i)$. With $QX=-X\cdot\partial X+(F\wedge F)^\sharp/2$, $QF=-\mathcal L_X F$, the factor for its differential is
$$
 -\sum_{\substack{i<j\\\mathrm{pairs\ of\ positions}}}
 \Delta_{ij}\wedge
 P\big((q_i+q_j,h_i+h_j,\xi_i+\xi_j),\ (q_s,h_s,\xi_s)_{s\ne i,j}\big).
$$
To define the summand restrict first to $\ker\Delta_{ij}$. There the fused vector belongs to $\ker(q_i+q_j)$. The common shifts fuse to the corresponding common shift, and $\Delta_{ij}$ kills all such shifts. Extend the pulled-back form off this kernel and multiply by $\Delta_{ij}$, independently of the extension.

On distinct tangent slots the two vector fusion gives $-q_j(u_i)u_j+q_i(u_j)u_i$. A tangent vector acting on an ordinary potential gives $-q_j(u_i)e$, and two ordinary potentials have zero fusion. Exterior multiplication by $-\Delta_{ij}$ before substituting the fused slot therefore gives precisely the alternating signs of the differential. Summation $S$ is preserved by fusion, and $\delta$ has even degree. The detection proof gives the formula on all polarizations. The formula squares to zero directly. Disjoint pairs cancel by exterior signs. On a triple, writing $a,b,c$ for the three pair forms, the sum is $a(b+c)+b(c+a)+c(a+b)=0$.

## The square of the momentum ideal

Test each vector by contracting a free bivector with its momentum, and each two-form by wedging a free potential with its momentum. Eliminate the last momentum by conservation. The remaining momenta form a generic five-by-$(n-1)$ matrix. At a rank-four point the changes in the last row, modulo its four horizontal rows, are precisely the normal directions. Since the zeroth coefficient is zero, changing the moving frame does not change the first derivative. Thus the stated vanishing implies order at least two along the smooth rank-four locus for each polynomial coefficient.

For completeness, the polynomials vanishing to order at least two there form a subrepresentation for row and column changes of basis. By the Cauchy decomposition of the polynomial ring each partition $\mu$ with at most five parts occurs once as a joint irreducible. Its highest vector is a product of leading principal minors of sizes $j$, with exponents $\mu_j-\mu_{j+1}$ and $\mu_6=0$. Its vanishing order at a generic rank-four point is $\mu_5$, since the smaller minors are generically nonzero and the fifth has a simple normal zero. For $\mu_5\ge2$ this vector is a multiple of the square of a five-rowed minor. The whole irreducible then belongs to the square of the maximal-minor ideal by row and column invariance. The reverse inclusion is immediate.

In the two-loop heat contact the fifth components of both holomorphic circuit rows are linear in $t$ and the other factors have no poles in $t$. Hence this contact has order at least two before integration and gives zero on the determining tests, whose degree is exactly one.

## Replay

~~~sh
clang++ -std=c++17 -O3 normal.cpp -o /tmp/normal-ward
/tmp/normal-ward | cmp - normal.log
~~~
