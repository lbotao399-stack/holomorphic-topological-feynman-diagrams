# Six gauge fields with any number of external trivectors

Use the odd gauge field, divergence-free vector and divergence-free trivector of [the primary theory](../../type-i/exceptional/). For this projection count one for a gauge field, two for a vector and zero for a trivector. This count is separate from length and derivative weight. Every internal edge removes exactly two. Use the ordinary gauge cubic (count three), the vector action on gauge fields, the closed cubic and the [complete four-gauge response](chains.md) (each of count four). They solve the local heat equation in counts through six at every number of external trivectors. The conclusion also holds on adding arbitrary interactions of count at least six. It does not settle higher counts.

Indeed, a tight graph with $l$ loops has $4l+2$ vertices and $5l+1$ internal edges, hence count at least $2l+4$. At one loop only the ordinary gauge hexagon has count six. At tree level one edge joins two vertices. Jacobi handles the two gauge cubics. Bracketing the gauge cubic with the count-four vertices gives zero by gauge invariance. For the response, the curvature $D_i$ is gauge closed, and in the potential pairing one may integrate by parts to exhibit that curvature on either side. Equivalently an exact shift of $j_i$ pairs to zero with the divergence-free vector. An interaction of count at least six can first enter at $6+3-2=7$.

The terms of count six with vector inputs are the Jacobi identity of vector fields, their Lie action on functions and the covariance of the response. To see the last one, the action on the gauge field is $-\mathcal L_{\bar X}A$, and the variation of $b$ from the closed cubic is $-\partial\iota_{\bar X} b=-\mathcal L_{\bar X}b$. The even infinitesimal Lie action preserves the volume, commutes with exterior differentiation, and acts naturally on all pairings in [the coefficient formula](chains.md#coefficients). Its integral is zero. Taking its odd coefficient first gives exactly the sum of the open and closed sewings. This leaves only the six-gauge projection.

## An endpoint identity

Keep the eleven-dimensional action units. For $i=1,2$ let $X(t_i)$ be the endpoint value of the stationary zero-mean vector, with $t_1=0,t_2=1$. Use $P=D_1+D_2$ and $j_P=j_1+j_2$. The closed variation from the first disk, denoted by $\delta$, sends $C$ to $\rho j_P$ and $b$ to $\rho P$. Since the profiles are stationary, only explicit occurrences of $C,b$ vary in computing $\delta W$. Thus
$$
 \delta W=\frac{\rho}2\int_0^1 dt\int
       \left[P(X,X)\Omega+g j_P\wedge F\wedge F\right].
$$
The open left derivative at each end is $-\rho X(t_i)^a\partial_a A_i$. Integration by parts on the two odd gauge slots gives the factor two cancelling the half in $j_i$. The inverse kinetic pairing has coefficient $1/\rho$. With $\{-,-\}_{\rm op}$ the open bracket, moving the second vector through the first gauge derivative gives
$$
 \frac12\{W,W\}_{\rm op}=-\frac{\rho}2\int
       [D_1(X(0),X(0))+D_2(X(1),X(1))]\Omega
       =\frac12\int [F(X,X)]_0^1\Omega .
$$

Differentiate the endpoint expression using [the profile equations](chains.md). With $BX$ the one-form of components $b_{ab}X^b$,
$$
 \tfrac12\partial_t[F(X,X)]
   =-\tfrac{\rho}2P(X,X)
     -\tfrac12(\partial(BX))(X,X)+F(\dot X,X).
$$
The middle term integrates to zero. In components the derivative hitting $b_{bc}$ is contracted with $X^aX^bX^c$, hence zero by closedness. The remaining $b_{bc}X^aX^b\partial_a X^c$ is $-X^a\partial_a(b_{bc}X^bX^c)/2$, a total derivative by zero divergence.

The [polarized five-dimensional identity](../../type-i/exceptional/tree.md#two-external-trivectors) gives
$$
 2F((b\wedge F)^\sharp,X)=-b((F\wedge F)^\sharp,X).
$$
In this ordering $b((F\wedge F)^\sharp,X)\Omega=(BX)\wedge F\wedge F$. Since $\dot X=-g(b\wedge F)^\sharp$, adding the two variations therefore gives
$$
\begin{aligned}
 \delta W+\tfrac12\{W,W\}_{\rm op}
 &=\tfrac g2\int_0^1dt\int(\rho j_P+BX)\wedge F\wedge F\\
 &=-\tfrac g6\int [Y\wedge F\wedge F]_0^1\\
 &=\boxed{\displaystyle
   \frac{g\rho^3}{6}\int(j_1\wedge D_1\wedge D_1+
                               j_2\wedge D_2\wedge D_2).}
\end{aligned}
$$
The factor three in the second line follows by parts in the two differentiated slots. The right side has no trivectors. It also contains no product of currents on opposite walls.

For six equal gauge colours in one factor put $a=B_i(Z,Z)/2$. In the polarized coefficient of $j_iD_i^2$ the undifferentiated slot comes first. Replacing the determinant on slots $1,\ldots,5$ by the determinant on $0,\ldots,4$ contributes a minus by conservation. The coefficient on the latter determinant is $-6!a^3$. Thus the sum of tree and heat contributions is
$$
        -120g\rho^3 a^3-\frac{15\hbar a^3}{(2\pi i)^5}=0
$$
by [the lower wall equation](physical.md#comparison-with-the-two-source-vertices). Full polarization supplies arbitrary colours since the momentum determinant carries the exterior sign. This also tests the normalization of the cubic transgression independently of any physical interpretation of the wall.

## Recovering every interval coefficient from the contacts

[ward.cpp](ward.cpp) takes three mutually orthogonal Cartan colours, each on two odd waves. The three resulting currents have independent covectors and momenta subject to overall conservation. Set $g=\rho=1$ in the homogeneous identity. Insert the third current as a distinguished mode in every position of the alternating tensor for the first two currents, then cycle the choice of distinguished mode. For the open term sum all signed decompositions of the external trivectors between two odd gradients. At $2m$ external trivectors the two new unknowns are the coefficients of $T^m$ in $f_P/4,f_R/4$ of [the interval response](chains.md#coefficients). The $1/4$ includes the two placements of the currents in the quadratic action with prefactor $1/8$. Every open pairing uses only the already determined coefficients, since its two odd gradient degrees are positive and sum to $2m$. Test both a single wall and two pairs on one wall with the remaining pair on the other. The [two columns of pairs](ward.log) show the two contributions and the endpoint value modulo $1\,000\,003$. For example with sixteen external trivectors the residues are $486646+513357$ and $960713+39290$, both zero modulo this prime. The [determinants](ward.log) of the two linear equations, starting at zero external trivectors and ending at sixteen, are
$$
 (670814,508419,696623,990034,955610,685935,800376,277679,794923)
        \pmod{1\,000\,003}.
$$
Thus the linear systems are nonsingular over the rationals. Since the endpoint proof supplies an exact solution, the Ward equations uniquely determine **both series** in the indicated two-tensor family through the last nonzero coefficient. The replay solves first, then compares to Bernoulli coefficients obtained by series division. At eighteen both columns vanish and the entire open pairing vanishes.

An [independent ordered-wave calculation](direct.py) expands all permutations without the subset recursion for the first three systems over the rationals. On its first probe the determinants for the unscaled $f_P,f_R$ are $-675/4,-11801985285,-110574736730046225/2$. The [two rational probes](direct.log) recover $(1/3,1)$, $(-1/180,-1/12)$ and $(1/7560,1/120)$. The uniqueness statement leaves more general local terms outside this family unrestricted.
