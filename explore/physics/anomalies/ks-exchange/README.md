# Kodaira–Spencer exchange in the four-gauge anomaly on the threefold

At **string order three** in the flat type-I model with gauge algebra $\mathfrak{so}(8)$ the pure-open and closed-exchange contributions cancel. Let $X$ be the common input colour, use the defining trace metric, and put $\Delta=\det(p_0,p_1,p_2)$ for four holomorphic momenta of sum zero. The fully polarized coefficient contains

$$
\frac{\Delta^3 (\operatorname{tr}X^2)^2}{(8\pi^3)^3}
\left(\frac{1}{960}-\frac{13}{960}+\frac{1}{80}\right)=0 .
$$

The three terms come from the pure-open three-loop graphs, a closed line in each two-loop theta, and two closed lines in the one-loop box. The entire four-colour tensor follows by polarization. The one-loop Green–Schwarz calibration is the only fitted coupling product. The three higher-order terms are fixed separately. [Direct calculation](exchange.py) · [Every marking](exchange.json) · [Earlier pure-open integrals](../REPORT.md)

The [all-order calculation on divergence-free fields](transverse.md) determines the closed cubic correction. The [minimal descendant construction](minimal.md) removes the transversality restriction and includes arbitrary scalar momenta.

## Field content and string order

Use the flat translation-invariant holomorphic local interactions and heat prescription of the [original anomaly calculation](../REPORT.md). In [Costello–Li, equations (16)–(20), (28), (32)–(33), (73) and (76)](https://arxiv.org/pdf/1905.09269), an internal closed edge uses two primary endpoints whose polyvector ranks add to two. Both ranks must be odd in type I, so both are one. In particular positive descendants and the top polyvector have no such contraction. Write $A$ for the gauge master field, $\mu$ for the vector master field. Both have odd shifted coefficient fields. On the open gauge slots the three possible cubics are the open interaction $A^3$, the disk $\mu A A$ and the purely closed $\mu^3$ sphere. Two closed slots and a single gauge slot would require an invariant linear form on the gauge algebra. It vanishes for $\mathfrak{so}(8)$ and for every perfect algebra.

For a connected local obstruction graph of geometric loop number $L$, the antiholomorphic degree with one heat mark requires $3L+1$ edges and $2L+2$ vertices. The edge derivative in the closed kernel is holomorphic and preserves this count. With four external flags the sum of valences equals three times the number of vertices. All interaction vertices have valence at least three, so every one is cubic. This excludes every higher-valence disk or closed contact, including those with more open slots in the descendant action. The fields in the calculation already include the ghosts and their Dolbeault partners. There is no additional ghost loop to add.

Write $c$ for the number of internal closed edges, $v$ for the number of spherical cubics, $d$ for the number of mixed disks. Then $2c=3v+d$. In powers of the string coupling $\lambda$, open propagators, open cubics, mixed disks, closed propagators and spherical cubics have respective exponents $1,-1,0,0,1$. The exponent of a connected graph is therefore
$$
 n-1=L-1+c-v,\qquad n=L+(d+v)/2 .
$$
The $3L$ derivatives of the geometric kernel, $c$ closed divergence derivatives and $d$ disk derivatives give exactly $3n$.

A nonzero tight kernel requires every positive-loop edge subset of loop number $b$ to have at least $3b+1$ edges. Indeed the differentials of its cycle voltage laws are supported there and kill its overall scale. This excludes self-loops, parallel edges and triangles. At positive loop number it excludes bridges too, since the complementary subgraph would have the same loop number. At $n=3$ the list is now short.

* $L=3$ gives the nine ordinary pure-open graphs.
* $L=2$ gives $d+v=2$. A spherical cubic would need three incident closed edges. The case $v=1$ has only two and $v=2$ would disconnect the spherical component. Thus there is a single closed edge. Suppressing the four bivalent sites gives three paths between two vertices. Their lengths sum to seven and each pair sums to at least four, giving $(1,3,3)$ and $(2,2,3)$.
* $L=1$ gives a box with one open external flag at each vertex. All four vertices are disks. The closed edges form one of its two perfect matchings.
* $L=0$ cannot fit the required six disks or spheres at two vertices.

The [graph census](exchange.py) independently enumerates the possible graphs through six vertices and all subsets of closed edges. For the two-vertex tree only the calibrated order-one exchange occurs.

## Derivatives, signs and calibration

Use $\kappa$ for the gauge metric. On a disk in slot order $(\mu,A,A)$ take the polarized tensor
$H(q-p)(\mu)\kappa(X,Y)$,
with $p,q$ the momenta entering on its two open slots. This is the result of antisymmetrizing (17) in its two gauge letters. A term longitudinal in the closed momentum is killed by the closed divergence. Orient a closed edge from tail to head, with positive current $y$ in that direction. For covectors $u,w$ on its two vector ends the extra factor is
$\rho\det(u,w,y)$,
by (28). Reversing the edge interchanges $u,w$ and negates $y$, preserving the factor. The parameters $H,\rho$ include the relative action and kernel normalizations. Only $\rho H^2$ enters here.

Thus with $p,q$ incident at the tail and $r,s$ incident at the head,
$$
 p+q=y,\qquad r+s=-y,\qquad
 \det(q-p,s-r,y)=-4\det(p,q,r).
$$
Internal open momenta at a tail are minus the oriented current and at a head are the oriented current. Every derivative is taken **before** Schwinger integration, including derivatives on the marked heat line. All these holomorphic derivatives insert the joint currents because the displacement exponential is linear in each displacement in its exponent. The additional factors have no heat-mark dependence at fixed lengths. In particular two insertions in the box are averaged together.

Use the [engine kernel](../../../../code/htk/CONVENTIONS.md) and the [ordered odd orientation](../colour.py). Put the external flags first, then all edge pairs tail before head. The permutation to the local words gives the sign. At each vertex take its external flag first and incident edges in edge order, moving the closed slot to the front at a disk. This rule applies to both propagating fields because their coefficient parity agrees. The one extra spatial derivative and the two vector indices at a closed line give exactly the displayed determinant. Expanding in the coordinate basis before pairing gives the same rule as an ordinary odd species with the symmetric momentum-dependent pairing $\rho\varepsilon^{abc}y_c$ under simultaneous endpoint exchange and reversal.

Write $N=1/(8\pi^3)$. The sign of the geometric integral times the Gaussian loop normalization is
$(-1)^{L+L(L+1)/2}N^L$
in the [original convention](../REPORT.md). The ordered heat exterior at an edge of time $t$ divided by the third power of the cycle determinant is $(-1)^L$ times the oriented cotree facet. That facet is $(-1)^{L(L+1)/2}$ times $t$ times the engine density. [Original incidence calculation](../../../six-d-Q3/verify/marked_volume.py). Thus the signs at $L=0,1,2,3$ are $+,+,-,-$. At the tree orient from the first vertex to the grounded second one, so the grounded tree determinant is $+1$. The two endpoints and the two pairs of external flags give divisor $2\cdot2!\cdot2!=8$. This agrees with the half-bracket of the two disks. On the two-loop graphs either an open or a closed edge can be marked. The computation checks the exterior and cotree facets at all 106 non-tree marks against the density and compares the derivative product with the conservation formula above. The tree has a single mark.

The one-closed-edge tree is therefore
$-12\rho H^2\Delta\kappa(X,X)^2$.
The pure-open box is
$N\Delta\operatorname{Tr}_{\rm ad}((\operatorname{ad}X)^4)/2$.
For the defining trace of $\mathfrak{so}(8)$ the adjoint quartic equals $3\kappa(X,X)^2$ by [Costello–Li, §III.B](https://arxiv.org/pdf/1905.09269#page=30). One-loop cancellation requires
$$
 \rho H^2=N/8 .
$$
This is a calibration of the product in the repository convention. It fixes neither individual coupling. Equations (16)–(17) alone do not specify its absolute value.

## Individual exchanges

On the theta with a marked closed edge, remove the closed line and join the two remaining slots of each disk by the gauge metric. The connected graph left has one cycle. Every attached branch containing an ordinary cubic brackets copies of $X$ and vanishes. Otherwise the four cubics lie along the same loop, giving the adjoint quartic up to sign. That sign can be measured using the cyclic three-colour bracket and unit third colour, with adjoint quartic two. The box gives the metric square. Since the kinematic tensor transforms by the third determinant power, its value at the first three unit covectors determines it everywhere, including singular momenta. Its alternating momentum sign cancels the exterior sign on permutations. Hence all terms multiply symmetric colour tensors.

The entries below include the local orientation and the factor $24/|\operatorname{Aut}G|$ for the **unmarked** graph. Summing all markings with this divisor gives exactly the marked stabilizers. The table omits the common coupling, Gaussian normalization, and geometric sign. Edge numbers refer to the [ordered lists](exchange.json), starting at zero.

| Graph | Closed edge choices | Number of choices | Per choice | Colour polynomial |
|---|---|---:|---:|---|
| $(1,3,3)$ | $0$ | 1 | $1/120$ | adjoint quartic |
| $(1,3,3)$ | $2,5$ separately | 2 | $1/180$ | adjoint quartic |
| $(1,3,3)$ | $1,3,4,6$ separately | 4 | $0$ | |
| $(2,2,3)$ | $0,1,2,3$ separately | 4 | $1/360$ | adjoint quartic |
| $(2,2,3)$ | $5$ | 1 | $1/180$ | adjoint quartic |
| $(2,2,3)$ | $4,6$ separately | 2 | $0$ | |
| Box | $\{0,2\}$ or $\{1,3\}$ | 2 | $2/5$ | metric square |

The two theta coefficients add to $7/360+1/60=13/360$. For $\mathfrak{so}(8)$ the earlier pure-open quartic is $-\kappa(X,X)^2/23040$. Restoring the three geometric signs and the tree calibration gives
$$
 \frac{24}{23040}-\frac{3}{8}\frac{13}{360}
 +\frac{1}{8^2}\frac45=0 .
$$

## Extension to a factorized quartic and scope

For an ordinary metric Lie algebra suppose the polarized one-loop quartic $T_1$ of the [universal insertion calculation](../q2-insertion/README.md) equals $a\kappa(X,X)^2$ with $a\ne0$. The algebra is perfect. Indeed any central $Z$ leaves the adjoint quartic invariant under $X\mapsto X+tZ$. Comparing the coefficient linear in $t$ gives $\kappa(X,X)\kappa(X,Z)=0$ identically, so $Z=0$. Invariance and nondegeneracy identify the centre with the annihilator of all brackets. The earlier result gives $T_3=-aT_1/90$. For the same vector exchange with disk metric $\kappa$, one-loop cancellation gives $\rho H^2=2aN$. Consequently the coefficient in units $N^3\Delta^3 a^2\kappa(X,X)^2$ is
$$
 \frac{24}{90}-2\cdot48\frac{13}{360}+4\frac45
 =\frac{4-52+48}{15}=0.
$$
This algebraic extension requires only the indicated tensor couplings. It does not construct additional string theories.

The sum is for the integrated four-gauge term on the flat patch. Under the homogeneous holomorphic local action convention there is no lower-order independent interaction that can change it. On the propagating fields, the degree-one ghosts and threefold integration require a cubic action. The scaling of [§II.I](https://arxiv.org/pdf/1905.09269#page=25) requires $3(r+1)-2m$ holomorphic derivatives at power $\lambda^r$ with $m$ vector slots. Three conserved momenta have only two independent members. In an invariant cubic every covector beyond the $m$ vector contractions would require a three-momentum determinant, which vanishes. Thus neither $A^3$ at $r\ge0$ nor $\mu AA$ at $r\ge1$ admits such a correction. A closed cubic correction can occur at $r\ge2$, but there is no four-gauge graph containing a closed cubic even at lower string order. In fact such a graph would require at least two disks or three closed incidences at a pure sphere, and no tree or box with four open flags can contain a pure sphere. These statements assume the stated translation-invariant holomorphic model and a fixed kinetic pairing. The separate [minimal construction](minimal.md) treats the first scalar descendant. Higher nonminimal fields and curvature-dependent terms on a global threefold are outside this calculation.

Run `python3 exchange.py` with NetworkX and SymPy installed.
