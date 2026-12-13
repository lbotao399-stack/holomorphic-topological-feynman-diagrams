# The first gauge correction in the twistor charts

In the [regular twistor variables](../README.md) for $\mathfrak{so}(8)$ with defining trace, the order-$\lambda$ polarized gauge interaction is
$$
 \boxed{\displaystyle
 \frac{\lambda N^2}{24}\, z^3 \det(dz,p,q)^2\,\kappa(X,[Y,Z])},
 \qquad N=\frac1{8\pi^3}.
$$
The first two gauge momenta are $p,q$. The three choices of pair give the same squared determinant after integration by parts. In (3) of the [overlap proof](../README.md#gluing-on-the-propagating-fields) one has $m=0$, $j=0$, $R=1$, $t=2$. This is the only possible derivative symbol in that sector. Its degree on the fields is four and there is no lower symbol of the given weights. At $R=0$ the odd value of $t$ forbids a correction. The displayed representative already glues pointwise. The four derivatives in the determinant square are all tangential, so they contribute $z^4$ on changing charts. The factor $(-z^2)^3$ from the fields times $(-1/z)^3$ from the coefficient, times the derivative and Jacobian factors $z^4 z^{-4}$, gives $z^3$.

[Exact reconstruction](gauge.py) · [Full receipt](gauge.json) · [Disk correction](../README.md#the-first-moving-mixed-correction)

## The order-two gauge anomaly

Use $e=dz$, and scale out $(N/2)^2$ by doing the calculation at $N=2$, $H=1/2$, $\rho=1$. The open propagator has weight $\lambda$ and the closed pairing on a directed edge has weight $\rho\det(\cdot,\cdot,y)$ with $y$ the edge current. Write $\alpha$ for the unknown coefficient of the new gauge cubic in these units. The [previous mixed calculation](../README.md#the-first-moving-mixed-correction) gives the corrected disk coefficient $1/2$ in the same units, multiplying $\lambda z^2\det(e,k,p)u(e)\kappa(X,Y)$.

To obtain the coefficient of $\lambda$ on four open labels, the bare graph order is $L+(d+v)/2=2$ where $L$ counts graph cycles, $d$ disks and $v$ spheres. Each correction to a vertex adds its power relative to the leading vertex. The [tight graph census](../../../physics/anomalies/ks-exchange/README.md#field-content-and-string-order) now gives five contributions.

* At $L=2$ the pure open graphs have path lengths $(1,3,3)$ and $(2,2,3)$ on the theta. Both hubs also carry the moving coupling $z$.
* At $L=1$ there is a box with two adjacent disks joined by one closed edge and two ordinary gauge vertices. Every box site has an exterior open slot, excluding spheres.
* At $L=0$ one tree joins a corrected disk and an ordinary disk by their closed edge. The other tree joins the corrected gauge cubic and the ordinary gauge cubic by an open edge. A sphere has no exterior open slot.

The powers of $N$ are respectively $N^2$ for the thetas, $N\rho$ for the box, and $\rho N$ for the corrected disk tree. Thus the unknown coefficient scales as $N^2$ as well.

We sum all 24 exterior permutations with their odd sign. Below the assigned momenta are $p_0,p_1,p_2,p_3$, the corresponding colours $X_0,X_1,X_2,X_3$. Use $\Pi_{ij}=\det(e,p_i,p_j)$ and
$$
 f_{ij,kl}=\kappa([X_i,X_j],[X_k,X_l]).
$$
Only three momenta are independent. A vertex with coefficient $z^a$ carries an extra momentum $he$ in polynomial kernels. With the fourth physical field chosen as anchor, replace its momentum by minus the sum of the first three, minus the sum of **all** additional momenta. This is done before evaluating the polynomial. The coefficient powers will be restored by differentiation.

### Trees

Orient the edge from the pair $01$ to the pair $23$. The symmetry divisor is $8$ for the unmarked tree, and there are two equivalent positions of the corrected vertex. Neither ordering introduces a sign in the tail-head convention. With the correction at the first end, the two contributions per exterior assignment, omitting the common power of $z$, are
$$
 D=\frac{1}{16}\kappa(X_0,X_1)\kappa(X_2,X_3)\, 2\Pi_{01}\Pi_{23},
 \qquad
 G=\frac14 f_{01,23}\Pi_{01}^2.
$$
The first includes the two disk coefficients, the second uses unit gauge correction. Indeed the flow $y=p_0+p_1+he$ gives the first disk factor $\det(e,-y,p_0)=\Pi_{01}$. Pairing the normal covector with the other end gives $\det(e,p_3-p_2,y)=2\Pi_{23}$. Extra normal momenta disappear from both trees.

### Box with one closed line

Use the cycle $0\to1\to2\to3\to0$ with the first edge closed. Write $a_i=p_i+h_i e$, so $\sum a_i=0$. Its kernel is $-\det(a_0,a_1,a_2)/6$ with positive ordered Wick sign and positive one-loop heat sign. The disk differences equal $y-a_0-p_0$ and $-y-a_1-p_1$ at the first and second vertices. Since the only surviving current factor is linear in $y$, the uniform four-edge simplex uses its exact mean $(a_0-2a_1-a_2)/4$, obtained by summing the four affine currents to zero. Thus the integrated insertion before differentiating coefficients is
$$
 -\frac{\det(a_0,a_1,a_2)\det(a_0+p_0,a_1+p_1,a_0-2a_1-a_2)}{24}.
$$
Multiply this by $f_{21,03}/4$. The two remaining gauge vertices along the open path give that colour order. The factor is $N\rho H^2\cdot4/8$, since the closed marking has four positions. The coupling powers here are $(2,2,1,1)$.

### Two-loop graphs

Use the [ordered theta edges](../../../physics/anomalies/ks-exchange/exchange.py) and $z$ on **each of the six vertices**. The ordered vertices have sign $-1$ from the permutation to the edge pairs, and the two-loop heat sign is $-1$. The net multiplier $N^2/4$ is one because both thetas have automorphism divisor four. The [series-parallel integration](../../../../code/htk) evaluates the bare two-loop determinant at each shifted source, with no further insertions.

For a transparent colour computation use $E_{ij}-E_{ji}$, $0\le i<j<8$. The metric is $-2$ times the identity and any bracket of two basis elements is zero or a signed basis element. On the first hub sum the $28\cdot12=336$ ordered nonzero brackets, taking the output as third colour with the bracket sign. Transport the three colours along the paths by bracketing on the left with the assigned exterior label at each bivalent site. The numbers of sites are $(0,2,2)$ or $(1,1,2)$. Apply the ordered bracket again at the far hub and take the unit metric pairing with the third colour. The six trace vertices and seven inverse metrics leave the factor $(-2)^{6-7}=-1/2$.

## Exact polynomial and colour tests

Every kinematic term has two determinants. For the pure thetas, the six-dimensional differential determinant has two three-dimensional blocks, one for each independent cycle. Expanding along the first three rows gives products of two three-minors. All currents are linear in sources. Thus each summand has degree at most two in **all** the additional variables $h_i$ together, since two columns parallel to $e$ in one minor give zero. The same bound follows directly from the tree and box formulas.

Let $F$ be that quadratic polynomial and $a=(a_i)$ the powers on the vertices. At $z=1$ the differentiated coefficient is exactly
$$
 F(a)-\sum_i\frac{a_i}{2}\left[F(\epsilon_i)+F(-\epsilon_i)-2F(0)\right]
$$
where $\epsilon_i$ is a unit assignment at vertex $i$. This sends $h_i^2$ to $a_i(a_i-1)$, and sends $h_i h_j$ for distinct vertices to $a_i a_j$. A term of degree $d$ in the normal covector restores a common $z^{6-d}$, counting the explicit normal factors in each correction. Hence the evaluation at $z=1$ keeps every coefficient.

Take the first three physical covectors as frame. This removes only the common squared determinant, so independent frames suffice by polynomiality. Each component has degree at most two in the three entries of the normal. Its values at zero, at the six signed basis covectors, and at the three pairwise sums of positive basis covectors determine it exactly. The normal is allowed to vary because the initial physical frame is arbitrary.

All colour tensors here are invariant under conjugation by the full orthogonal group. Flipping the sign of a single axis kills every assignment using that axis an odd number of times. Of the $28^4=614656$ ordered colour tuples, $7336$ remain. Simultaneous permutations of the eight axes, up to the common signs of reversed generators, give ten orbits. The script constructs the full list and checks disjointness and coverage.

| Four labelled basis colours | Orbits | Size of each |
|---|---:|---:|
| One generator four times | 1 | 28 |
| Two doubled generators sharing an axis | 3 | 336 |
| Two disjoint doubled generators | 3 | 420 |
| Four generators around one cycle | 3 | 1680 |

After the exterior sums call the two theta terms $T_{133},T_{223}$, the box $B$, and the two trees $D,G$ as above. The 100 independent tests give the following identities of the complete tensors
$$
 T_{133}=-D/2+G/6,\qquad
 T_{223}=-D/2,\qquad B=-G/3 .
$$
For example the ordered colours $01,12,23,03$ and the normal $(1,1,0)$ in the momentum frame give $(2/3,0,-4/3,0,4)$ in order $T_{133},T_{223},B,D,G$. The disjoint doubled example $01,23,01,23$ gives $(2,2,0,-4,0)$. Thus
$$
 T_{133}+T_{223}+B+D+\alpha G=(\alpha-1/6)G,
 \qquad G\ne0.
$$
Restoring the loop scale gives $(N/2)^2/6=N^2/24$ as claimed. The conclusion pertains to the calibrated heat prescription and the regular-field variables. It uses the physical derivative on every moving coefficient, including both internal hubs.

Run `python3 gauge.py` to compare against the archived receipt. The checker imports the earlier graph conventions, NetworkX and the repository kernel package.
