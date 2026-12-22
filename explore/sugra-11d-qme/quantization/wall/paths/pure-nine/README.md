# Vanishing of the pure reflection-odd coefficient at order nine

The integrated reflection-odd cohomology of the pure gauge and vector complex for $\mathfrak{so}_{16}$ vanishes in total degree twenty-two at spatial weight $45+h$ for $h$ vectors. Start with the [translation calculation](pure.md). Its remaining terms are point transport cochains with $h$ positive divergence-free vector arguments, $s$ symmetric closed two-form currents acted on by the full Lie derivative, and a tensor of type $w$ acted on only by the linear fields. The table gives the complementary weight $\lambda=(9-w_5,\ldots,9-w_1)$.

| Type | $w$ | $\lambda$ | $(h,s)$ |
|---|---|---|---|
| 0 | $(5,5,2,2,2)$ | $(7,7,7,4,4)$ | $(5,1),(7,0)$ |
| 1 | $(4,4,2,2,2)$ | $(7,7,7,5,5)$ | $(4,2),(6,1),(8,0)$ |
| 2 | $(4,3,3,3,1)$ | $(8,6,6,6,5)$ | $(4,2),(6,1),(8,0)$ |

Put $K=h+s-4$ and $n=\lambda_5=K+1+s$. Use the [relative complex](../seven-transport/#relative-representatives-and-the-contraction-equations). A positive linear cohomology degree costs at least three vector slots. This leaves at most four momentum strips with $s<n$ additional covectors, except at $h=8$ in linear degree three. There it leaves five vectors without currents. Fixing a quadratic leaves four strips and only two additional covectors, so every invariant closed nonlinear five-cochain vanishes by generation. These checks justify passing to relative representatives at fixed weight.

Let $Q,L_3,L_4$ be the spaces of divergence-free homogeneous fields of orders two, three and four. Use the [alternating bracket](../eight-transport/#eight-vector-transport-at-determinant-order-eleven) $\Psi_j$ on $j$ quadratics. For a relative closed cochain $C$ write $H$ for its restriction to $K$ initial quadratics. The other four arguments are called ordinary slots. A vector slot has momentum $p$ with polarization $u$ satisfying $p(u)=0$. A current has symbol $p\wedge\varepsilon$ with $\varepsilon$ modulo $p$. In width counts use exponent $n$ with auxiliary vector labels of Young symmetry $\lambda-(n^5)$.

## More than K quadratics

With $K+1$ quadratics only three ordinary momenta remain. Take them to be the first three coordinate covectors. In the missing directions four and five one needs $2n$ lower labels. The $2(K+1)+s$ available labels are insufficient for $s>0$. At equality all upper labels are horizontal and only the nine commuting fields
$$
                  z^a z^b e_i,\qquad 4\le a\le b\le5,\quad 1\le i\le3
$$
occur. Here $e_i$ denotes a coordinate vector and $z^i$ its coordinate function. Type 2 vanishes since its auxiliary shape $(3,1,1,1)$ requires four directions.

For types 0 and 1 use respectively three and two auxiliary exterior triples of vectors, symmetric between triples. Their highest summand contains the required shape. The restriction with $K+2$ quadratics vanishes since $2(K+2)<3n$ when $s=0$. Insert one further unused commuting field $X=z^a z^b e_i$ in the closure equation. In each of the first two auxiliary triples put the two horizontal vectors different from $e_i$, and complete the triples with $e_a,e_b$ respectively. Any third triple stays horizontal. Use horizontal ordinary polarizations. The polarization corrections vanish. In the Hessian of every inserted field the horizontal output label must be $i$ to restore a horizontal triple without repetition. Both vertical labels must be restored, forcing the inserted field to be $X$. The remaining coefficient is one or two up to sign. This kills the restriction on $K+1$ quadratics. In particular $H$ has ordinary vector orders at least three.

## Four independent momenta

Closure now gives
$$
        \operatorname{Alt}\mathcal L_X H=0\quad\text{on }\ker\Psi_{K+1}.
$$
The Lie action moves the ordinary arguments only. Since quadratic brackets raise Taylor order by one, this equation holds on full vector jets, extending by zero on constants. We solve
$$
                  H=\operatorname{Alt}\mathcal L_X F+G\circ\Psi_K .       \tag{1}
$$
Here $F$ has $K-1$ distinguished quadratics and $G$ has one cubic and $K-2$ quadratics. Both have the four ordinary arguments. The alternating sums have unit coefficients with the exterior signs. The Lie commutator and alternation show that both terms solve the compatibility equation on ordered ordinary slots.

Complete the four momentum rows by a fifth row to an invertible matrix $B$. The [frame formula](../seven-transport/#ordered-five-momentum-calculation) uses $\det(B)^n$, transforms vectors by $B$, covectors by $B^{-1}$ on the right and a field $Y$ by $BY(B^{-1}z)$. The completing row has degree zero. Infinitesimal invariance under its changes by rows $j=1,\ldots,4$ is the system of four shears $R_{5j}$, using the matrix units of that formula. Together these conditions remove the completing row. The resulting functions are regular on independent rows and extend polynomially by normality. Indeed the product of the vector incidence hypersurfaces and the free potential pairs is normal, the dependent row locus away from zero rows has codimension two, and a zero row costs at least four. Potential arrays vanish on gradients, so polynomial Koszul exactness in each potential gives the required closed-current symbols.

Fixing an ordinary vector of order $l$ leaves three rows. Counting the two missing directions in $F$ and $G$ respectively gives
$$
       2(K-1)+l+s\ge2n,\qquad 3+2(K-2)+l+s\ge2n .
$$
Thus the ordinary vector orders are at least $4+s$ in $F$ and $3+s$ in $G$. This will distinguish the placements of the low slots except for a second cubic when $s=0$.

### Two and three insertions

The [orbit calculation](orbits.cpp) uses the [frame action](frame.hpp) and the [one-form polarization correction](../eleven-cycle/#five-independent-momenta) on every current. For types 0 and 1 dualize each exterior triple to a covariant alternating pair. This gives exponent seven and respectively three or two such pairs. For type 2 use exponent six with one covector and two symmetric vectors. The latter tensor product contains the required summand by contracting or removing the trace. One may solve (1) in these larger spaces and project back.

At a frame a row polarization cannot carry its own row label. The upper vector slots alternate and the current slots are symmetric under permutations of their respective rows. Simultaneous coordinate permutations also contribute the determinant sign to the indicated power. For a distinguished monomial let its charge count lower fifth labels minus upper fifth labels. Their total must equal the frame exponent plus upper fifth labels minus lower fifth labels on the other inputs.

| $K$ | Type | $H$ | $F$ | $G$ | Primitive shear rank | Independent incoming values |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 0 | 9614 | 0 | 380 | 0 | 380 |
| 2 | 1 | 2680 | 0 | 94 | 0 | 94 |
| 2 | 2 | 2918 | 0 | 86 | 0 | 86 |
| 3 | 0 | 79053 | 405 | 13430 | 4356 | 9200 |
| 3 | 1 | 62729 | 270 | 10514 | 2929 | 7662 |
| 3 | 2 | 72855 | 270 | 11608 | 2833 | 8876 |

The [integer elimination](rational.py) gives the exact shear rank on the two primitive arrays together. Adding the coordinate values of (1) successively selects the independent incoming values by modular rank increase. Since the initial shear rank is exact, these coordinates are independent on allowed primitives over the rationals. The [integer bracket relations](relations.py) give 3300 tests in $\ker\Psi_3$ and 16023 in $\ker\Psi_4$. The selected coordinate rows stacked with the shears on $H$ and the compatibility tests give full rank in every row of the table. Hence (1) holds.

### Four insertions

Here $h=8$, $s=0$, $n=5$. Work first on ordered ordinary slots. Use [one active row](../seven-transport/#ordered-five-momentum-calculation), row four, and retain the fifth completing direction. Filter by the fourth momentum degree $m$ increasing. In the compatibility equation at order $m-1$ only the row-four action can see the order $m$ of $H$. It has the row-four Hessian and the row-four polarization correction. The shears impose homogeneous conditions at each $m$ since changing the completing row does not change the physical momenta.

Let $W$ be the plane of directions four and five. The spectators are the three other polarizations and the auxiliary tensor, including the determinant. At fixed $m$ process the total spectator weight in $W$ from high to low. In both the active action and the shears, a matrix unit taking a spectator label from the first three directions into $W$ uses a higher input weight already handled. Retain the full $GL(W)$ action on the spectators, and all indicated matrix units on the active polarization and inserted fields. The restrictions of the spectator polarization spaces $u_i^i=0$ for $i=1,2,3$ are stable under these operations.

The spectator types that can contribute are
$$
       (\det W)^d\operatorname{Sym}^p W,\qquad
                 5\le d\le8,\quad 0\le p\le 11-d .
$$
Indeed the tensor gives weights between five and eight in either coordinate, the three spectator polarizations increase the upper bound to eleven, and four quadratics supply at most eight lower fifth indices. In a monomial with $r$ fifth labels in the symmetric power and active polarization $e_f$, $f\ne4$, the required charge of the fixed fields is
$$
                       d+r+\mathbf1_{f=5}.
$$
Their fourth weight added to $d+p-r$ is the momentum degree $m$. Here ordinary weights count upper labels positively and lower labels negatively.

**Lifting the shear equations.** On the ordered primitive arrays of (1), the four commuting shear operators define a complex. In degree zero use the arrays at the required charge. In degree one take four copies at charge larger by one, and in degree two six copies at charge larger by two, with alternating shear labels. The maps are the shear equations and their alternating commutators. Total charges on $F,G$ are at most six and seven. Thus degree two occurs only for $G$ at $d=5,r=0$ with horizontal active polarization. Its inputs are $(z^5)^3e_i$ and two distinct $(z^5)^2 e_j$ with outputs in the first four directions.

The map onto degree two is surjective. In a top input replace one cubic lower label five by the shear label $k\le4$. This is a retained cubic coordinate, with divergence correction if necessary. Its coefficient in the shear of the pure cubic is $-3$, up to the common basis normalization. It distinguishes the top input and the acting shear, since actions on the other labels leave the cubic pure. This gives an independent coordinate for every alternating pair of shear labels by placing the value in the other component of the degree-one array. The same argument applies before or after taking the leading spectator weight.

The [leading calculation](graded.cpp) finds the rank of the primitive shear equations equal to the dimension in degree one minus the dimension in degree two for every type. Surjectivity gives the matching upper bound in characteristic zero. Hence this leading complex is exact in degree one. In particular a solution of the leading shear equations lifts to a solution of the full shear equations. Indeed any residual equation at the next lower spectator weight is a degree-one cocycle by commutation, so can be canceled at that weight. Repeat to the bottom. The construction preserves the chosen momentum degree since the complex is graded by it, with the shift for a shear label four included. There are therefore no further constraints on the leading primitive.

**Leading compatibility.** Use one unrestricted variable $B$ on $L_3\otimes\Lambda^3 Q$ for the factorization of the alternating Lie action through $\Psi_5$. Independent changes of $B$ come from the dual of the Lie chain differential
$$
 L_3\otimes\Lambda^3Q
       \longrightarrow (L_4\otimes\Lambda^2Q)\oplus
                         (\Lambda^2L_3\otimes Q).
$$
On $A\otimes X\wedge Y\wedge Z$ the two terms are the cyclic sums of $[A,X]\otimes Y\wedge Z$ and $[Y,Z]\wedge A\otimes X$. Its composition with $\Psi_5$ vanishes by Jacobi. At charges five through nine the numbers of independent such changes per polarization and spectator monomial are respectively $20044,4516,672,48,0$.

Use coordinate rows for independent Jacobi changes and independent incoming values of (1), with the latter computed after the primitive shear equations. Set $H$ to zero at $m<3$. Stack the shear equations on $H$ and the compatibility equations on every five-tuple of distinct quadratic basis fields of the required charge. The [two-prime calculation](replay.log) gives full rank on $H,B$ throughout. Here are the dimensions and incoming ranks for $H$.

| $d$ | $p$ | $H$ | $F$ | $G$ | Primitive shear rank | Incoming |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 0 | 19240 | 292 | 7504 | 3936 | 3490 |
| 5 | 1 | 21944 | 304 | 8584 | 4224 | 4228 |
| 5 | 2 | 22137 | 304 | 8656 | 4224 | 4300 |
| 5 | 3 through 6 | 22140 | 304 | 8656 | 4224 | 4300 |
| 6 | 0 | 2704 | 12 | 1080 | 288 | 738 |
| 6 | 1 | 2897 | 12 | 1152 | 288 | 810 |
| 6 | 2 through 5 | 2900 | 12 | 1152 | 288 | 810 |
| 7 | 0 | 193 | 0 | 72 | 0 | 72 |
| 7 | 1 through 4 | 196 | 0 | 72 | 0 | 72 |
| 8 | 0 through 3 | 3 | 0 | 0 | 0 | 0 |

The equations separate by the three weights in directions one through three of the active polarization and the inserted fields together. Permuting these directions gives equivalent blocks. The code keeps one ordered weight representative and fixes the unused coordinates to zero. The counts include the full arrays. For the incoming values one can always extend to $B$ by the Lie identity. The independent Jacobi changes then fix the selected $B$ entries without changing $H$. Thus full rank proves (1) on every leading block.

At order $m$ choose $F$ at order $m+1$ and $G$ at order $m$. Lift their shears as above. The full Lie action on the other three rows contributes at order $m+1$, while omitted spectator terms in the active action occur at lower spectator weight. The ordered subtraction preserves compatibility by the Lie identity and ordinary orders at least three by the bounds on $F,G$. This proves (1) by finite descent. Alternate over the four ordinary arguments and project the auxiliary tensor to the required type.

## Extending the primitives

The ordinary vector slots of $F$ have order at least four. Alternate the distinguished quadratic placements to make it a relative primitive. At $K+1$ quadratics a surviving term in its boundary would have to bracket two of them and put the resulting cubic into an ordinary slot, which is impossible. At $K$ quadratics subtracting this boundary leaves $H=G\circ\Psi_K$, with the sign of $F$ chosen accordingly.

Only $s=0$ can give another cubic in $G$. Fixing it leaves three ordinary momenta, which we put along the first three directions. The total number of remaining lower field labels is
$$
                     3+3+2(K-2)=2n .
$$
Thus each field has horizontal output and all of its lower labels in the last two directions. Denote the resulting spaces of quadratics and cubics by $Y,Z$ of dimensions nine and twelve. All the fields in $Y$ commute.

Apply closure on $K+2$ quadratics. Terms retaining $K+1$ quadratics vanish. The other terms insert a bracket into $H=G\circ\Psi_K$. Swapping the two disjoint bracket pairs has even sign, so this tests the symmetric part of $G$ in the two cubics. Use $K$ distinct elements $Y_i$ of the quadratic basis of $Y$, and two more quadratics $X,X'$ of charge one in the two missing directions together. Then $[X,Y_i],[X',Y_i]$ belong to $Z$. Number the $K$ slots starting at zero. The resulting tests are, up to a common sign,
$$
 \sum_{\substack{0\le i,j<K,\ i\ne j\\\text{ordered slot pairs}}}
 (-1)^{i+j+\mathbf1_{i<j}}
 [X,Y_i][X',Y_j]\otimes
       Y_0\wedge\cdots\widehat Y_i\cdots\widehat Y_j\cdots\wedge Y_{K-1},
$$
with the surviving slots kept in their original order and symmetric multiplication in $Z$. The [exchange calculation](exchange.py) gives ranks
$$
     702=78\cdot9,\qquad 2808=78\binom92
$$
for $K=3,4$. Thus the tests span $\operatorname{Sym}^2 Z\otimes\Lambda^{K-2}Y$ in each case, proving alternation between any two cubic arguments. There is no further choice in extending $G$ to a cochain. Move the $K-2$ quadratics and any cubic to their indicated positions with the alternating sign. The boundary on $K$ quadratics is $G\circ\Psi_K$ up to an overall sign. Subtract it to kill $H$.

## Lower restrictions

For $K=4$ use the [eight-vector descent at fifth weight five](../eight-transport/five.md). For $K=3$ use the [order-nine double and single restrictions](../seven-transport/nine-current.md).

For $K=2$ only a single quadratic restriction remains. Its five ordinary momentum slots consist of $5-s$ vectors and $s$ currents. Use the [ordered single-insertion test](../seven-transport/#removing-the-single-contraction) on a vector as row five. The fifth weight before inserting the quadratic satisfies
$$
                   3=n-s\le d\le\lambda_1+4-s\le11 .
$$
At $d=3$ the test with fifth order at least three gives zero. At larger $d$ it gives an ordered primitive of fifth order at least four. Each potential costs at most one inverse determinant and the primitive has no fixed field indices. Thus it is polynomial with all vector orders at least $n-s=3$. The [potential argument](../seven-transport/five.md#one-active-row) applies in each current separately. Alternate the vector slots and symmetrize the currents. The primitive vanishes on quadratics, so its boundary removes the single restriction. Generation finishes the proof.

## Replay

Run the [script](replay.sh) with Python 3.10 or later and a C++17 compiler. The [support test](pure.md) is separate. The [orbit](orbits.cpp) and [graded](graded.cpp) programs use the shared [frame operations](frame.hpp). The [sparse rank](../seven-transport/rank.hpp) and [residual elimination](../eight-transport/residual.hpp) have the same lower-bound semantics and accumulator checks as in the [eight-vector replay](../eight-transport/#replay). The orbit tests use at most 24 terms of absolute coefficient at most 100, four choices of acting field, four doubled quadratic expansions and two matrix units. The sum in the trial scalar product is bounded by $24\cdot100\cdot4\cdot3^4\cdot40^2\cdot1012<2^{63}$. The graded calculation needs only ordinary elimination. It uses at most five doubled quadratics, scalar weights at most eleven and two matrix units, and reduces on every accumulation.
