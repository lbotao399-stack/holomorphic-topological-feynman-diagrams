# The fourth-order straight crossing at every transverse angle

For the [ordered defining lines](../../README.md) at spectral separation $z=z_A-z_B$, let $x=\theta/\pi$ with $0<\theta<\pi$, let $P$ exchange the two factors, and write $I$ for their identity. With the [quantum connection](../../quantum-line/README.md) the original graph integrals give
$$
\begin{aligned}
 z^4[\hbar^4]R={}&
 P\left[\frac{N^3x^3}{8}+N\left(-\frac{3x^2}4+\frac{3x}4-\frac16\right)
 +\frac{3x/4-2/3}{N}-\frac1{6N^3}\right]\\
 &+I\left[N^2\left(-\frac{x^3}{8}+\frac{3x^2}{8}-\frac x4\right)
 +\frac{3x^2}8-x+\frac{13}{24}
 +\frac{5/12-x/4}{N^2}+\frac1{24N^4}\right].
\end{aligned}
$$
For the ordinary path-ordered exponentials subtract
$$
 8\gamma\left[\left(\frac{Nx}{2}-\frac1N\right)P+
 \left(\frac12+\frac1{2N^2}-\frac x2\right)I\right],
 \qquad \gamma=\frac{N^2}{144}+\frac{N^2}{48\pi^2}+\frac1{24}.
$$
This is the sum of the [57 ordinary chambers and quantum insertions](../assembly.md). The proof uses the [perpendicular value](../k4/identity.md) as integration constant and derives the angular differential equation using two Stokes calculations. The determinant equation and the Yang--Baxter equation are not assumed.

The [independent heat calculation](../../../../../notes/reviews/2026-12-13-angular-regularization.md) tests the scale bounds. A [second derivation](../../../../../notes/reviews/2026-12-13-angle-variation.md) evaluates the angular square contributions and checks the matrix. The [rank calculation](rank.md) proves that exactly two transverse angles have a singular fourth-order coefficient.

[Collision limits and heat prescription](limits.md) · [Orientation and normalization](signs.md) · [Algebraic replay](variation.py) · [Checks](variation.json)

## 1. Varying the angle

Use the complete differential-form propagator, including the ghost contractions. The exact order and signs of its exterior products are in [the orientation calculation](signs.md). Take all endpoint orderings, including the graphs that vanish at fixed angle. They can have nonzero boundary terms in an angular family. Each graph is weighted by the inverse order of its automorphism group with lines, orders and any test slots distinguished. Equivalently label the vertices and all their slots and divide by the factorials for relabeling. This convention is important when opening a local subgraph.

The line coupling on a holomorphic matrix polynomial $X$ at the line is denoted by
$$
 E(X)=X+\gamma\hbar^2 X'',
$$
where primes differentiate in the spectral coordinate. We can set the common cubic jet coefficient to zero in this proof. An identical $\hbar^3\partial_z^3$ coupling on the two lines would enter at fourth order only on one direct exchange and would cancel between its ends. The constant first derivative translation was already set to zero.

Use the angular family with the first line fixed and the second rotating. Put $d\theta$ first in the orientation. Apply [the collision calculation](limits.md) to the closed product of forms on this family. The upper angle integral minus the lower one is the sum of the following local terms, integrated over the angle interval. The *same calculation* also applies to the angular family of a two-input line link. A link here means the relative configuration of a colliding group at unit radius, modulo its common translation. In both families the other variables retain their original integrals.

1. A bulk group with $v$ vertices and $e$ internal edges, leaving $k=3v-2e$ flags unpaired inside it, has $2e+v-1=4v-k-1$ internal relative form degrees on a sphere of dimension $4v-5$. Its internal differences do not depend on any common motion. The only possible term has **four flags**.
2. For a group on one line let $m$ be the number of consecutive line slots and $v$ the number of bulk vertices. Its $k=3v+m-2e$ free flags include any external test inputs in the group. The relative sphere has dimension $4v+m-2$ and the internal form has degree $4v+m-k$. Translation along the line cancels from all internal differences. There is at most one additional differential, $d\theta$. Hence there are just **two flags** on either line or **one flag** on the rotating line. Adjacent endpoint coincidence is included, with $v=0,m=2$.

In each count, all surviving outer form slots are evaluated at the collapsed point. In particular, a missing relative differential cannot come from an exterior propagator. This follows from the rotation and scaling estimate in [Section 2 of the limits proof](limits.md#2-the-estimate-at-a-finite-collision). For a line group the holomorphic Taylor degree on its open flags is
$$
 h=e-v+j=\frac{v+m-k}{2}+j,
$$
where $j$ is the total derivative order already used on the internal propagators. A decorated Wilson slot exposed directly to an input instead differentiates that input and adds its own order to both the total jet degree and the power of $\hbar$. With these conventions $h$ counts exactly the power used up in the contraction. The bulk Taylor degree is $e-v+1$.

Disconnected line groups give no additional operations. For each component with a line point the simultaneous line translation of that component annihilates its internal forms. For a pure bulk component all four translations do so in the fixed-angle fiber. At least one relative translation survives the quotient by overall translation and radius, except for the two isolated endpoints. To see this on a generic configuration, choose a positive radius on a nontrivial component using its internal distances. Translating another component along the line leaves that radius fixed. In a rotating family use this vector at fixed angle. The case of only isolated endpoints has no forms and only the adjacent pair has the required degree. A similar translation count applies to disconnected bulk groups.

## 2. Bulk faces

With four outgoing flags the number of vertices is even. Two bulk vertices give the three resolutions of a four-valent vertex. Their common radial integral multiplies
$$
 ([a,b],[c,d])+([b,c],[a,d])+([c,a],[b,d])=0
$$
by invariance of the trace pairing and Jacobi. In fact reordering the four slots by the indicated cycles is even, with identical position integrals at the contracted vertex. Including vanishing resolutions is valid since their differential forms vanish before Stokes.

At four vertices the internal edges number four. Reflecting one real horizontal coordinate of every relative point changes the orientation by $(-1)^3$ and the propagators by $(-1)^4$. The surviving jet only uses spectral coordinates. This integral vanishes.

At six vertices the internal edges number seven. A proper bulk group of this size can occur in the two-input test with total $v+m\le8$. For clarity, it cannot occur in the crossing with $v+m\le8$ since the four outgoing flags would need at least four exterior slots and an endpoint on each line. In the test there are two additional open slots. There is no need for larger bulk groups in either family. A group with seven vertices has the wrong parity, and eight would leave no line points.

Here is the vanishing at six vertices. The relative differential count is saturated, $2e=3(v-1)-1$. A vertex of internal degree zero or one would contradict the internal bound on the other five vertices. Hence there are four bivalent vertices and two trivalent vertices. The Taylor degree $e-v+1$ is two, so each monomial leaves an unmarked bivalent vertex. Its two incident propagators convolve to zero.

For this last assertion choose a radial section and translation using other vertices, as justified in [the section change](limits.md#5-passing-to-a-span-or-an-edge-gauge). Use compact positive edge heat cutoffs. At fixed heat times for displacements $U-A,U-B$ the bulk integral over $U$ uses three partial differentials and $dz_U$. The remaining covector is given by antisymmetric minors of the two vectors
$$
 (x_U-x_A,y_U-y_A,2\bar z_U-2\bar z_A),
 \qquad (x_U-x_B,y_U-y_B,2\bar z_U-2\bar z_B).
$$
This follows by taking the two relative two-forms, with respectively two and one of the three partial differentials at $U$, and adding the reversed assignment. The Gaussian means are collinear with the endpoint difference, and the centered covariance is symmetric in the two indices. All such minors average to zero. This proof also applies if one of the neighbors is a Wilson endpoint.

## 3. The two-input line operation

Write $B(E)(X,Y)$ for the sum of the two-flag line links with ordered holomorphic test polynomials $X,Y$, including their two distinct endpoint orders and the principal contact at a single vertex. It is the coefficient sewn onto the remaining flags in Stokes. The signs of each of the two-input operations share a factor $(-1)^L$ when there are $L$ slots before the inserted pair, by [the sewing rule](signs.md#sewing-a-line-face). This common factor is irrelevant when the operation vanishes.

The two tree contacts together are
$$
 [E(X),E(Y)]-E([X,Y]).
$$
This follows also for higher jets from the spherical moments in [the tree calculation](signs.md#the-two-tree-operations). In a two-flag link reflection of the normal horizontal coordinate to the line reverses orientation by $(-1)^v$ and gives $(-1)^e$ on the propagators. The undressed odd orders vanish. There is no first derivative coupling, and all derivative orders in $E$ are even. In particular the order-one part is zero.

For the undecorated order-two part $v+m=6$. We spell out why holomorphic tests with either index zero have no uncomputed contribution.

* A same-line exchange vanishes on the line, a tadpole is zero by color, parallel internal edges have zero wedge, and the full triangle is zero. A vertex with two attachments to the line gives zero also on a fixed-angle link. With line parameter $p$ and relative spectral variable $z$, the attachment is its fixed-point two-form plus a term $dp\wedge(y\,d\bar z-2\bar z\,dy)$ up to the common scalar and sign. The fixed-point forms are in three partial coordinates, the $dp$ coefficients are equal, and each wedges to zero with the other fixed-point form. This covers attachments with zero, one or both parameters held fixed.
* Thus $v\ge3$. At $v=3$ the bulk graph is a chain, with one line attachment per vertex and one input at each end. If either end has zero jet degree, its convolution vanishes by the unmarked bivalent calculation in Section 2. At $v=4$ only a four-cycle remains. The two unattached vertices carry the tests. Again a test of degree zero gives a vanishing convolution. When both degrees are one the [fixed-heat four-cycle calculation](../../quantum-line/README.md#the-two-four-cycle-types-at-every-positive-schwinger-parameter) gives zero for both placements. At $v=5$ the six bulk edges exceed the internal form bound. The same reasoning excludes contributions from a zero-degree input in a disconnected group.

For the remaining chain each input has degree one. The [original six-word calculation](../../quantum-line/README.md) and [its ordered orientation](signs.md#the-ordered-two-input-chain) give exactly
$$
 \left[\frac{N^2+2}{2}\left(\frac1{36}+\frac1{12\pi^2}\right)
       +2\left(\frac1{36}-\frac1{24\pi^2}\right)\right][X',Y']
 =2\gamma[X',Y'] .
$$
This cancels the order-two tree term. We have proved $B(E)=0$ through order two **on arbitrary holomorphic polynomials**. It also vanishes through order three by the reflection argument. In the crossing, a two-flag group must leave at least one power of $\hbar$ outside itself. In fact for the outside with $V$ bulk vertices and $M$ ordinary endpoints, the remaining undeformed order is $(V+M+2)/2$. Therefore no higher two-flag operation is needed.

## 4. A second Stokes identity determines the one-input term

Let $D(X)$ be the one-flag line insertion including its increasing-radius sign in [the sewing rule](signs.md#sewing-a-line-face). Its angular differential is understood. At order $h$ the surviving Taylor input is $X^{(h)}$. The output is equivariant by contraction of invariant tensors. The defining endomorphisms are the sum of scalars and the traceless adjoint module, in which the simple Lie algebra occurs exactly once. Thus this map is scalar multiplication on $X^{(h)}$.

The one-flag term starts at order one since the group must contain at least two points. Reflection gives zero at even orders because there is now one angular differential as well. At order one $v+m=3$. The only connected candidate has two line points at one bulk vertex. The other possible connected graph has a parallel pair. The [rotating vertex integral](signs.md#rotating-the-one-input-graph) has value $-1/(2\pi)$ and color $-N X'$, so
$$
 D(X)=\hbar\frac N{2\pi}X'+\hbar^3 d_3 X'''
 \quad\pmod{\hbar^4}.
$$
To determine $d_3$ it is essential to vary a link integral too. For a direction $F$ of the linear jet coupling, denote by $B'(E)F$ the coefficient of $s$ in $B(E+sF)$, using the same ordered graphs. This just replaces one line slot at a time.

Apply Stokes on the family of two-input links at total orders through three, with the inputs fixed polynomials of total jet degree equal to the order. The two endpoint integrals are equal by simultaneous rotation of the horizontal variables. Use a rotation-invariant global link section. A proper collision restricts its center and radius constraints to the outer link, with the multiplicities of the collapsed points in the center and norm. These are allowed sections by the calculation in [the limits proof](limits.md). Explicitly, to take a holomorphic Taylor coefficient, the constraints can be replaced by the same ones taken on the collapsed coordinates. The mean of a group of bulk spectral variables changes linearly with the common center and is independent of its relative coordinates. For a group collapsing onto the line the spectral part of the total squared norm from that group is a sum of relative $|z_i|^2$. It has no positive holomorphic Taylor coefficient. The line translation constraint is horizontal. Thus there are no additional test terms from fixing the overall link.

The bulk terms cancel by Section 2. For a proper two-flag line group the remaining undeformed order is $(V+M)/2$, with $V+M>0$ since the whole link is excluded. Thus the inner operation is required at most through order two and vanishes by Section 3. A one-flag group consumes the angular differential. Its remaining integral is exactly a fixed-angle two-input link, with one slot replaced by the one-flag jet. This includes the cases in which the remaining slot directly holds one of the two tests. The one-flag sewing sign is independent of the number of preceding Wilson slots. Consequently
$$
 \boxed{B'(E)D=0\pmod{\hbar^4}.}
$$

For the multiplicities in this identity, open a distinguished consecutive substring on the line and label its $k$ free flags in all $k!$ orders. Contracting the two labeled factors restores the graph with that chosen group, with the compensating $1/k!$ for the harmless flag labeling. For $k=1$ this is exactly one choice of the replacement slot. For $k=2$ the antisymmetry of the labeled operation matches the change of the outer flag permutation. Equivalently, apply orbit-stabilizer to the group of relabelings acting on a graph with a chosen colliding subset. The stabilizer is given by the inner and outer relabelings matching on the flags. This also accounts for the intermediate diagrams that are zero only after color or exterior contraction.

There is a second solution through this order, namely
$$
 D_*(X)=\hbar\frac{N}{2\pi} E(X').
$$
Here is a direct check of the needed infinitesimal translation identity. In the tree contacts, differentiating all the line positions by one common spectral displacement gives
$$
 B'(E)(E\circ\partial_z)(X,Y)
 =B(E)(X',Y)+B(E)(X,Y')
$$
by Leibniz. The same identity holds for the undecorated order-two links. In the section of ordered span one the bulk variables range freely. Translating the common line spectral parameter and every bulk spectral variable by the same amount preserves the kernels, the ordered span and the volume. Thus the derivatives on the line attachments equal the sum on the two tests. This argument is valid at finite heat cutoffs, where the change of variables and its holomorphic derivative are ordinary Gaussian operations. The estimates for differentiated top integrals in [the limits calculation](limits.md) give the same equation in the limit. A connected order-two link with fewer than two line points already vanishes by the internal edge bound. Odd order one, with or without a spectral derivative, is zero by horizontal reflection. It follows from Section 3 that $B'(E)D_*=0$ through order three.

Since $D-D_*$ begins at third order, only the two tree contacts can multiply that difference at this order. Writing $\delta=d_3-N\gamma/(2\pi)$, subtraction gives
$$
 0=\delta\left([X''',Y]+[X,Y''']-[X,Y]'''\right)
  =-3\delta\left([X'',Y']+[X',Y'']\right).
$$
Take $X=(z-z_B)^2 a/2$ and $Y=(z-z_B)b$ with $[a,b]\ne0$. This forces $\delta=0$. In particular the cubic one-input term cannot be discarded or chosen independently.

## 5. Integration and comparison

Return to the crossing. A one-flag group leaves at least the other line outside and thus at least one power of $\hbar$. The preceding result suffices through fourth order. Summing the insertion $D_*$ over every slot of line B differentiates the ordinary product of its endpoint kernels and couplings with respect to $z_B$. The cutoff comparison for differentiated top forms again applies. With $z=z_A-z_B$ this proves
$$
 \partial_\theta R=-\hbar\frac N{2\pi}\partial_z R
 \quad\pmod{\hbar^5}.
$$
The calculation was on an arbitrary compact subinterval of the transverse range. In particular it is an identity between the integrated coefficients throughout that range.

For $C_n(x)=z^n[\hbar^n]R$ the equation gives
$$
 C_4(x)=C_4(1/2)+\frac{3N}2\int_{1/2}^x C_3(t)\,dt.
$$
The [integrated cubic coefficient](../../quantum-line/README.md#5-ward-cancellation-and-the-complete-cubic-crossing) is
$$
 C_3(t)=\left(\frac{N^2t^2}{4}-t+\frac12+\frac1{2N^2}\right)P
 +\left(-\frac{Nt^2}{4}+\frac{Nt}2+\frac{t}{2N}-\frac N6-\frac2{3N}-\frac1{6N^3}\right)I .
$$
Using the [perpendicular integral](../k4/identity.md) for the two integration constants gives the polynomial at the top of this note. The ordinary coefficient follows from the [individual quantum insertions](../exchanges.md#quantum-line-at-fourth-order). In the language of [the series comparison](../assembly.md#comparison-and-rank-dependence) this establishes $u(x)=q(x)=r(x)=0$ for the full transverse interval. The proof determines the total scalar combinations. The separate individual chambers still have the convergent series given in that calculation.

Run `python3 -B signs.py` and `python3 -B variation.py` from this directory with SymPy for the algebraic checks. These check the contact signs, finite shape exclusions, formal differentiated jet expressions, both angle integrations and the framed matrix through fourth order. The convergence and Stokes arguments are given above and in [limits.md](limits.md).
