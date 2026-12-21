# The unrestricted gauge comparison for the octic disk

Use the [two primary fields](../columns.md) and allow **all** gauge jets, including the undifferentiated ones. Retain the invariant integrated complex in five directions and differential $Q_0+\delta$, with $Q_0A=A^2$. Other passive constants can be set to zero since none is contracted. For the level-two rank-five constant $B_{0,2}$, remove this one odd factor whenever present. This increases length by five, leaves weight fixed and changes only the overall sign of the differential on its coefficient.

With $H^t$ denoting cohomology in the resulting length $t$, one has
$$
 \begin{array}{c|l}
 \text{weight}&\text{unrestricted gauge jets}\\ \hline
 10&H^7=H^{12}=H^{13}=0\\
 15&H^{15}=\text{one positive pure-gauge line for each simple factor}.
 \end{array}
$$
Exchange leaves the diagonal line in the second row. In particular at weight fifteen a closed coefficient of length fifteen is zero modulo the bracket ideal on the pure-gauge test with one momentum zero, as specified below.

## At a point and after total derivatives

Split off the undifferentiated gauge letters. The remaining positive gauge ideal and the primary coefficients carry the action of the constant Lie algebra $\mathfrak g=\mathfrak e_8\oplus\mathfrak e_8$. On this tensor product the point differential is the sum of the constant Lie algebra cochain differential with coefficients, and the positive differential including $\delta$. Indeed splitting a positive derivative label gives its two positive sublabels and the ordinary constant action. Both disk currents are invariant positive expressions. By the finite-dimensional semisimple Lie algebra cohomology theorem, taking the constant differential first leaves $H^*(\mathfrak g)$ times the positive invariant coefficients. Each coefficient space here is finite at fixed weight and length. Taking the invariant scalar cocycles in the constant slots and positive invariants gives an actual comparison map, inducing this isomorphism on the first page.

For translation use the [exterior resolution](../columns.md#passing-to-the-integrated-equation). Write its exterior degree $h$ as complementary horizontal form degree $5-h$ by the volume form. A horizontal coefficient has total length equal to its field length minus $h$, and total weight equal to its field weight plus $h$. With the [total product and signs](../descent.md#the-ordered-disk-and-its-transgression) its differential is $Q_0+\delta$ plus $(-1)^{|x|}d$ on a coefficient of parity $|x|$, where $d$ is horizontal exterior differentiation.

The displacement of a constant letter by $d$ must be included. Use the usual primitive-generator theorem for the cohomology of a compact simple Lie algebra, complexified. The $E_8$ exponents $1,7,11,13,17,19,23,29$ give one exterior generator in degrees $3,15,23,27,35,39,47,59$ per factor. A primitive corresponding to an indecomposable invariant polynomial $U$ of degree $m$ can be represented at horizontal form degree zero by the Chern–Simons transgression $\operatorname{CS}(U)^{(0)}$. Use the **whole** $\operatorname{CS}(U)$ in the horizontal comparison. Its term of form degree $k$ has field length $2m-1-k$ and field weight $k$. Thus multiplication raises total length by $2m-1$ and leaves total weight fixed. Its differential is $U(dA)$ in the total product since $\delta$ vanishes on gauge letters. Consequently only $m=2$ can have nonzero differential in five form degrees. For $U=B_i/2$ this last term is $-D_i$ in coefficient-first notation.

More explicitly, adjoin the exterior generators to the positive invariant horizontal complex and send them to these transgressions. Define their differentials by the preceding formulas. Filtering by horizontal form degree recovers the point comparison on the associated graded. This gives a quasi-isomorphism of total complexes. For weights ten and fifteen the total complexes compute the ordinary integrated cohomology on the original field side and on the positive field side separately. An unrestricted gauge factor is free over momentum, and otherwise positive translation homology has weight at most five by the [syzygy bound](../columns.md#passing-to-the-integrated-equation).

Now filter the smaller model by the number of exterior primitive generators. The differential from a transgression lowers that number. Its first page is the **integrated** positive cohomology tensored with the exterior generators. At these weights positive integrated length is strictly positive. Hence a degree-fifteen generator cannot contribute at total length fifteen or below. There remain only the two degree-three generators. With $j$ of them the required positive length is $t-3j$ for $0\le j\le2$.

## Positive rows with both exchange parities

The [two-column](../columns.md) and [three-column](../three.md#from-the-point-to-the-integrated-equation) comparisons apply before exchange. At weight fifteen they leave one extra line per factor at length fifteen only. Each admits a representative with fifteen first gauge derivatives. In fact the only excess-zero discrepancy is the full rectangle. Its positive representative is closed by constant gauge invariance, and no other comparison term has that discrepancy. The [colour test](colour.md) detects this line. All remaining computations use the even two-form $R$ of length two and the odd four-form $M$ of length three with $\delta M=3\tau R\wedge R$, $\tau\ne0$.

For completeness the [replay](unrestricted.py) uses the ordinary derivative labels. A closed $r$-form with $k$ derivatives has diagram $(k+1,1^{r-1})$. At a weight with $s$ nonzero entries the multiplicity is $\binom{s-1}{r-1}$, by choosing the entries below the first box. Use symmetric powers for $R$ and exterior powers for $M$. At determinant power $n$ retain $k<n$. In exterior degree $h$ extract the highest weight obtained from $(n,n,n,n,n)$ by subtracting one from each of its last $h$ rows. This is the complement of the exterior factor in the rectangle. The alternating sum gives the integrated dimension by the same homology bound.

At weight ten, lengths $7,12,13$ require the positive lengths
$$
    1,4,6,7,9,10,12,13 .
$$
The only possible current products are $R^2,R^3,M^2,R^2M,R^3M,R^5$. All six integrated dimensions are zero in the [exterior rows](unrestricted.log). Hence all three unrestricted groups vanish.

At weight fifteen, to treat length fifteen and all incoming maps from fourteen, use
$$
  \begin{array}{c|ccc}
   &j=0&j=1&j=2\\ \hline
   t=14&14&11&8\\
   t=15&15&12&9 .
  \end{array}
$$
The only nonzero integrated current spaces at these lengths are $M^3$ at nine, $R^4M$ at eleven and $R^3M^2$ at twelve, each of dimension one. The [three-column maps](../three.md#from-the-point-to-the-integrated-equation) give injection out of $M^3$ and surjection onto $R^4M$.

For the remaining map let $X,Y$ be the vectors dual by volume to the two four-form arguments and $v$ the vector dual to $R\wedge R$. Use the polarization of
$$
             v^c(\partial_cR_{ab})X^a Y^b .
$$
The expression is alternating in $X,Y$. Vary the first vector by $v$ and omit the nonzero common disk coefficient. Take $R_i=p_i\wedge t_i$ with $(p_i,t_i)$ in order
$$
 (e^2,e^3),\ (e^4,e^5),\ (e^1,e^2),\ (e^2,e^3),\ (e^4,e^5),
 \qquad Y=2e_1-e_2 .
$$
The momentum of $Y$ is $-e^1-2e^2-2e^4$ and annihilates it. Among the $5!$ ordered assignments the middle pair $(e^1,e^2)$ must occupy the differentiated slot. Each vector dual to a product must use one of each of the other two types, giving $2^4=16$ assignments of value $-1$. The other 104 vanish. The second variation agrees by the odd sign and alternation. This proves injectivity out of $R^3M^2$.

Thus the first page has no current term at length fifteen, nor any incoming term at fourteen. The two extra lines at fifteen are in filtration zero, so no differential can leave them. This proves the unrestricted comparison.

## Nonexactness of the first octic

At weight five the [rank-five level-two first disk](../descent.md#the-ordered-disk-and-its-transgression) for the single adjoint trace is the top-form term of the degree-eight transgression with its given nonzero scalar. The invariant is indecomposable. On $e_1+\mathrm i e_2$ in Cartan coordinates its quadratic vanishes while its eighth trace is $64+48+8=120$ from the rotation roots in the first two axes, the other rotation roots and the half-sign roots respectively. The lower even invariants are powers of the quadratic by the [sextic calculation](../top.md#the-sextic), and all odd traces vanish.

The horizontal cocycle has total length $15-5=10$ and its term at exterior degree five is the nonzero scalar primitive $\operatorname{Tr}_{\rm ad}(A^{15})$ times $8!7!/15!$ before multiplying by the disk coefficient. A total boundary would already be a field boundary at this maximal exterior degree and field weight zero. There the only fields are constant gauge letters. This contradicts primitivity. Taking the translation resolution first still detects this integrated class at weight five. Positive translation homology requires a product of constrained fields only, since a single unrestricted gauge factor is free. At this weight, products of the two primary fields alone have field length at most the field weight and total length at most five. They cannot supply a term or an incoming differential at total length ten. The first disk is therefore nonexact even allowing the two primary fields.

## Changing the order-two primitive

Fix the order-zero and order-one vertices. Two order-two solutions differ by a leading cocycle. In the sector without the odd constant its length is seven. After factoring out the odd constant it is twelve. Both groups vanish as proved above. Hence their difference is the integrated leading variation of an even generator $G$ of order two, incorporating the sign of the odd factor.

For the full interaction $I$ use the [marked operation](../top.md#the-correction-at-higher-orders) and integrate the polynomial equation
$$
               \frac{d I}{ds}=\mathbf Q_I G
$$
through order three, keeping the components of lower order fixed. The order count makes this triangular. In order two only $Q_0+\delta$ acts on $G$. At order three the derivative uses only the specified lower components, so the solution at $s=1$ exists by ordinary integration of polynomials. The curvature derivative is the marked contact of the curvature with $G$. If the first residual is of order three, every such contact is of order at least four. Indeed in the [order estimate](../top.md#the-correction-at-higher-orders) fix the curvature site. The other distinguished site $G$ contributes at least $2-1=1$ when its contractible closed count exceeds its order. Otherwise the stronger bound for no such sites gives at least one for a loop, and a tree has just one edge and adds at least $2-1=1$. Thus the order-three curvature is constant during transport. Discarding the transported order-three vertex changes the residual by a leading boundary. This proves independence of the order-two choices in the obstruction group.

## Two pure-gauge tests

Use fifteen gauge slots in five consecutive triples of colours $X,Y,Z$. For the first test take momenta $(e^i,e^i,-2e^i)$ in triple $i$. For the second use the following first six momenta in the $e^1,e^2$ plane and leave the remaining triples unchanged,
$$
 (0,0),\ (1,-1),\ (1,1),\ (-1,0),\ (1,-3),\ (-2,3).
$$
Both sums are zero. Take the pure-gauge coefficient modulo the ideal of the three brackets in [the colour calculation](colour.md). An integrated leading boundary gives zero there for either test. An open variation inserts a bracket. A closed variation inserts a metric or a quartic and leaves an invariant tensor of thirteen or eleven gauge slots. By the [colour comparison through thirteen](../fourth.md) every such odd tensor contains a bracket in its Lie words. This proves the assertion also for variations of unrestricted representatives. Total derivatives vanish by conservation.

A positive length-fifteen representative has exactly one derivative on each gauge field. Thus it vanishes on the second test, called SPECIAL, because its first gauge momentum is zero. The first test, called STANDARD, identifies the positive line with the determinant multiplicity. Indeed the fifteen odd first jets are alternating on the tensor product of the colour space with the five derivative directions. In the exterior Cauchy decomposition the derivative determinant cubed pairs with the colour rectangle $(5,5,5)$. Evaluating the alternating tensor on the five triples $(X\otimes e^i,Y\otimes e^i,Z\otimes e^i)$ gives its determinant-fifth-power polynomial on the colours. This equivariant map of the irreducible colour summands is nonzero by taking three independent colours and the exterior product of all fifteen basis slots on their three-dimensional span. The momentum coefficients contribute the additional nonzero factor $(-2)^5$. The map identifies the ideal part by bracket substitution as in the [degree-fourteen image calculation](../review/AUDIT.md#image-and-nilpotence). Consequently a closed residual has zero image on SPECIAL, and STANDARD detects its remaining class. These statements apply to the sum of contacts.
