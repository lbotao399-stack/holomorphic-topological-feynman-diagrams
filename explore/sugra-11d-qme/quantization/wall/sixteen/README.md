# Exceptional wall comparison in gauge length fifteen

Use the [relative jets and weights](../current.md). For sixteen gauge slots with no spectator, see [the transport argument](sixteen.md). The inclusion of the free closed two-form current computes the integrated gauge cohomology through gauge length fourteen. At gauge length fifteen the additional point generator has determinant weight three. At visible order six with one vector or at order seven with three vectors, the integrated cohomology in gauge length fifteen is zero. In particular all sectors with at least one vector at order six and at least three at order seven reduce to currents. The independent current injection in the Bianchi degree holds through order seven.

## Colour map at sixteen

Use the ordinary colour tensors of [the fifth-order calculation](../../../../type-i/exceptional/fifth.md). Adjoin the diagonal coinvariant of the Schur functor $S_{(5,5,5)}L$ evaluated by the alternating tetrahedron of [the tetrahedron calculation](../../../../type-i/exceptional/octic/colour.md). The resulting map is an isomorphism through fifteen letters and injective at sixteen. Its cokernel at sixteen has shape $(8,4,4)$ with multilinear dimension $60060$. The [character computation](verify.py) gives
$$
 355246037162-355245977102=60060.
$$
Here the quadratic octic term uses its symmetric square. The first bracket on the three-row generator has character $s_{554}e_2-s_{555}h_1$, giving the three shapes $(6,6,4),(6,5,4,1),(5,5,4,1,1)$ once each. The action relation is injective in this first step, either by acting on the three individual rows or by symmetry of the distinguished letter with every row slot. At sixteen letters the $(6,6)$ action is injective by fifth.md and the $(10,4)$ action by the [five-letter action check](action.md#relative-degree-two-without-a-table).

As in fifth.md, project to the reflection-even restriction on $\mathfrak{so}_{16}$ and then to products of even cyclic pieces $C_q$. Polarization and disjoint rotation cycles separate all formal trace products through sixteen individual letters. For a single generator of total letter number $a$, its highest possible total cyclic degree is $a$ and the next possible degree for even traces drops by two. Substitution of brackets preserves the cyclic degrees. We give all additional separation tests at sixteen letters.

### Products and two-row projections

For two octics first project to two cyclic degrees eight. If $A_j$ and $B_j$ are normalized symmetrized traces with $j$ of the arguments equal to $Y$ and the rest $X$, the top tensor here is
$$
 32400 A_0B_8+\frac{20160^2}{128} A_4B_4.
$$
The even parts give the first term. The odd product is $20160^2 e_8(x_1y_1,\ldots,x_8y_8)$ on Cartans, with $e_8$ the elementary symmetric polynomial. The coefficient of the square of the fourth power sum is $1/(2\cdot4^2)$ and each power sum is half the vector trace. Apply $(\partial_u\partial_t-\partial_v\partial_s)^k$ to the corresponding tensor of binary polynomials, then identify the variable pairs $(u,v),(s,t)$, exactly as in [the two-row calculation](../../../../type-i/exceptional/pair104.md). For $k=0,2,4,6,8$ the coefficients are
$$
 3207600,\quad -609638400,\quad 256048128000,\quad 0,\quad 126414618624000.
$$
At $k=6$ use cyclic degrees ten and six. The elementary polynomial contributes $20160^2 A_5B_3/60$ and the projected coefficient is $-17557585920000$. This separates all five shapes. No other generator product at sixteen letters has either of these cyclic degrees without extra factors.

The additional product of $(10,4)$ with the metric is detected by degrees ten, four and two at its initial length. Separate the single fourteenth trace with a metric in degrees fourteen and two. The product of $(6,6)$ with two metrics and that of a twelfth trace with two metrics are separated by degrees six, six, two, two and twelve, two, two. Pure one-octic products at total cyclic degree sixteen have a factor of degree eight with four metrics, and pure metric products use only degree two. These statements use highest total cyclic degree first, with single high traces taken before their factorizations.

At degree fourteen take the single fourteenth trace first. For $(10,4)$ take the projection to degrees ten and four of pair104.md and additionally degrees eight and six. In the eighth trace the coefficient of $t_6t_2$ for vector traces is
$$
 \binom82+\frac{128\cdot8!}{4\cdot2880\cdot8}=84.
$$
The even gradient pairing contributes $8(-180)\cdot2\cdot84\,(A_1B_6+A_7B_0)$. The odd product contributes $-20160^2 A_4B_3/(2\cdot4\cdot3\cdot4)$ from the seventh elementary polynomial. The fourth binary projection above gives $-219469824000$. The [two tests](pair16.cpp) jointly have the predicted 46 copies in 30 shapes. For the second projection redistribute two of the ten words of the first symmetric row to the second before the independent cyclic projections. Multiplicity one follows by Pieri.

The product of $(6,6)$ with a metric uses degrees six, six and two. At length fourteen in the two-row factor the single exceptional shape $(8,5,1)$ requires the projection to six, four and two in fifth.md. In this projection retain length four on the two-trace. The [fixed test](rows16.cpp) on the original column gives residue $125$ modulo $1009$. The extra metric in total length sixteen has length two, so multiplication cannot identify the factors. The degree-twelve trace with a metric is separated first by degrees twelve and two.

At degree twelve take the twelfth trace and then $(6,6)$. The [three tests](rows16.cpp) of fifth.md on these new columns have rank 905 across 124 shapes. They use degrees $(6,6),(6,4,2),(4,4,4)$. For the last, choose two words in each symmetric row and send them to a third block, leaving two blocks of four. This is the same nonzero Young map up to scale. Choosing traces that do not annihilate the map certifies the required lower bounds. Lower cyclic degrees for the earlier generators separate as in fifth.md.

### The new three rows

In the alternating tetrahedron use $X=x+uE_\alpha$, $Y=y+vE_{-\alpha}$ and $Z=z+tH_\alpha$ with the root convention of [the tetrahedron calculation](../../../../type-i/exceptional/octic/colour.md) and
$$
\begin{aligned}
 x&=e_1+\mathrm i e_2,\qquad y=e_3+\mathrm i e_4,\qquad \alpha=e_7-e_8,\\
 z_0&=e_5+\mathrm i e_6,\qquad z_1=e_7+e_8+\mathrm i(e_5+e_6).
\end{aligned}
$$
Use the Euclidean Cartan form as in that root replay. The [coefficient of $uvt$](chip.cpp), averaged under reflection of the first coordinate, is respectively $1209600$ and $-4838400$. The replay uses the same four path families and differentiates each of the five determinants by the product rule. The Cartan entries commute with the chosen root triple. They span a totally isotropic three-plane.

This test has exactly one bracket in the even cyclic decomposition. Every nonzero bracket must involve the three perturbations, so at most two brackets are possible, and the total number must be odd. All three perturbations must lie in the same trace by invariance of individual factors under the root $\mathfrak{sl}_2$. A separate unbracketed factor of degree above five is excluded by the five alternating columns. Each pure Cartan metric vanishes. The bracketed trace has degree at most six, since the other symmetric inputs are limited by those columns. Hence the only possible cyclic degrees are $(6,4,4)$ and $(2,4,4,4)$. In the latter the three pure traces are proportional to the product of fourth power sums on the three disjoint Cartan supports, which doubles on passing from $z_0$ to $z_1$. In the former the degree-six trace vanishes at $z_0$ by disjoint support from the root directions. Thus the difference
$$
 -4838400-2\cdot1209600=-7257600
$$
proves a nonzero $(6,4,4)$ projection. This sector contains no lower generator after the earlier high-degree projections are removed. In particular a cyclic degree-six piece at its minimal length would be symmetric in six slots, so the sole bracket must occur in that piece. Its first-bracket shape is $(5,1,1)$. Inside $(5,5,5)$ the remaining two blocks give the unique complement $(4,4)$.

To check the three children after inserting one further bracket, take its image in the first-bracket part of a four-trace, leaving the other four-trace unbracketed. The following description explains the [three integer evaluations](three_rows.py). A dual test on the first-bracket part of $C_q$ uses a linear form $s$ and a two-form $\omega$. For bracket inputs $b,c$ and $q-1$ singletons, evaluate $s\wedge\omega$ on $b,c$ and one singleton, multiply the values of $s$ on all others, and sum over the distinguished singleton. The defining adjoint relation cancels in pairs. This test spans the dual hook by equivariance.

For three row inputs $x,y,z$ let $s,t,u$ be the linear forms for the three blocks and let $\Gamma=s\wedge\omega$, with $\omega$ decomposable. The initial three-row projection tested on those forms is proportional to
$$
 \Gamma(x,y,z)\big((s\wedge t\wedge u)(x,y,z)\big)^4 .
$$
Indeed with the three inputs restricted to their span, the first factor gives a determinant and the remaining three symmetric powers give the fourth power of the determinant, both with multiplicity one. The proportionality is nonzero since the tests span the three dual factors. Substitute a bracket in a $z$ slot and keep its assignment to the $t$ block. Exactly one of the four determinants must then supply the bracket slot. Test the new bracket in that block with the alternating form $t\wedge\omega'$, writing $\ell=(t\wedge\omega')(b,c,-)$. The resulting polynomial up to a common nonzero factor is
$$
 \Gamma(x,y,z)(s\wedge u)(x,y)
 ((s\wedge t\wedge u)(x,y,z))^2 (s\wedge\ell\wedge u)(x,y,z).
$$
This formula extends by polarization from the highest tensor $(x\wedge y\wedge z)^4(x\wedge y)$ for $(5,5,4)$. The calculation takes its lowering operators, tensors with the bracket pair, then solves the three relevant highest conditions on the resulting weight spaces. Each has multiplicity one. The values at $(6,6,4),(6,5,4,1),(5,5,4,1,1)$ are $701208580800,2269292530050,-5228876632980$. Thus all children are detected.

This finishes injectivity at sixteen. It gives no surjectivity claim there.

## Integration and the first extra class

Use the same resolved translation and Lie chain complex as in the [current proof](../current.md) with the [action kernels through seventeen](action.md). For each of the three Schur factors the augmentation kernel has first possible degree $18-1=17$, so the resolved comparisons compute ordinary integrated cohomology through degree fifteen. Products with additional positive factors preserve the bound. The two-row factors vanish by the odd-five-dimensional first-jet calculation.

For the three-row factor project the positive Lie cobar algebra to the abelian odd space of five first jets. This is a quasi-isomorphism by the tensor calculation in the current proof and is compatible with corrected translations, since ordinary derivatives of the first jets project to zero. Filter first by exterior degree and then by Lie chain degree to preserve the comparison. The Schur factor becomes determinant cubed. Suspended Lie chains give a symmetric algebra on the five first jets, which here have suspended degree zero. Corrected translations act by the spectator derivatives minus multiplication by these five independent variables. Their Koszul complex eliminates the variables and has no higher homology, by substitution of the mutually commuting spectator derivatives. Hence in degree fifteen one is left with the determinant cube and arbitrary spectator coefficients.

At $n=6,h=1$ the remaining shape has width $6+1-3=4$, but the one vector's dual four-form needs $35-15-4=16$ derivatives. At $n=7,h=3$ the remaining width is seven and the three vector factors need $50-15-12=23$ derivatives. The symmetric derivatives on each vector slot occupy at most the remaining width. Thus $16>4$ and $23>3\cdot7$ give zero. This comparison uses an isomorphism of colour cochains through fifteen and injectivity at sixteen before the translation quotient. The higher-degree calculations refer only to the unrestricted comparison model.

## Replay

Run `bash replay.sh` with Python 3, NumPy, SymPy and a C++17 compiler. Each fixed column lists the block sizes before the slash and a zero-based permutation after it, in hexadecimal. Use the consecutive columns of the highest shape, with distinct labels increasing down each column. Alternate in each column and take the listed right-nested brackets. For two rows of lengths $a\ge b$ use $b$ consecutive skew pairs and $a-b$ additional arguments in the first row. The evaluation projects to symmetric powers of those rows. The two-row cyclic tests use integer linear forms on cyclic words or symmetrized $3$ by $3$ matrix traces, always computed modulo $1009$. The action test uses one reserved first letter for the adjoint and evaluates on linear forms on associative words. Each accepted column adds a pivot. The character verification checks every requested multiplicity independently of the column search.
