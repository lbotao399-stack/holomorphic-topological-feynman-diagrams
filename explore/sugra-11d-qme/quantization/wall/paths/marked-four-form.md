# Two fourth traces and five metric currents

For the [unrestricted two-spinor lift](spin-lift.md), the pure coefficient with two vector arguments, five copies of $D$ and two copies of $C_4$ is a boundary. Its accompanying triple and metric completion can be removed with it. This result uses one fourth trace as a spectator throughout the point calculation.

## One spectator

Consider the point complex on five copies of a common closed two-form $D$, one closed four-form $C_4$ and a single exterior tensor $U$ at the origin of rank $p$, $0\le p\le5$. There can be arbitrary jets on $D,C_4$. With the weight $40+h$ of the [marked scaling calculation](marked-scaling.md), the point cohomology in degrees zero and one vanishes.

Indeed the complement of the rank-four open of $D(0)$ has codimension three. The comparison on that open in the [stabilizer frame](../isotropy.md#the-stabilizer-of-a-constant-form) is unchanged by the four-form jets, since their transport intertwines the coordinate change and raises the number of vector ghosts. At each Taylor order the four-form is a permutation summand of a symmetric derivative tensor times the exterior power. Its defining closedness relation is preserved under the full transport.

Write $y$ for the four symplectic coordinates and $z$ for the vertical coordinate. The stabilizer comprises horizontal Hamiltonian fields fixing the origin and vertical fields $\psi(y)\partial_z$ with $\psi(0)=0$. The two scaling weights of a vector and a two-form are as in the moving-frame calculation. Give an order-$u$ four-form weight $2(u+4)$ and $U$ weight $2p$, with no two-form count on either. The combined weight $P+5s$ at $s=5$ is $80$. In the frame it gives zero on each horizontal slot and ten on each vertical covariant slot. It gives minus ten on each vertical ghost. The base de Rham contraction therefore leaves only
$$
                      b=8+v ,
$$
where $b$ counts vertical covariant indices on $U$ and on the four-form and its derivatives, and $v$ is the number of vertical ghosts. This difference is preserved under the stabilizer action. The other weight $P+s$ acts trivially on the base and gives the total derivative count on the remaining jets with $D$ constant. Consequently at stabilizer degree $j$ the number of derivatives on the four-form, in addition to its four indices, plus the Taylor orders on the vector ghosts is
$$
                           40+j-10-4-p .
$$

Take the stabilizer calculation at $j=0,1$ on representatives invariant under the linear symplectic group. This is sufficient since the linear Lie actions act trivially on cohomology by the insertion homotopy and the fixed-weight spaces are completely reducible. At $j=0$ at least $40-10-4-5-8=13$ horizontal derivatives fall on the four-form. At $j=1$ test the vector on linear and quadratic fields. At least
$$
                     41-10-4-5-2-9=11
$$
horizontal derivatives still fall on that four-form. They are symmetric. Every symplectic invariant is a sum of pairings, and no two of these derivatives can pair with one another. At most one can pair with each exterior tensor by alternation. At most three others can pair with the vector and its derivatives. Thus both tests vanish. The same bounds hold with the closedness constraint by equivariant splitting at each order.

Hamiltonian polynomials of degrees two and three generate the horizontal algebra. Indeed each homogeneous polynomial degree is irreducible under the linear symplectic algebra, and the bracket of $y_1^3$ with a power of the conjugate coordinate produces a nonzero polynomial one degree higher. The same argument from linear vertical functions generates the vertical ideal by the horizontal action. A one-cocycle zero on these generators is zero by the cocycle equation. Hence there is no contribution in degrees zero and one, including the products with base cohomology, which proves the point assertion.

## Two cuts

For the pure coefficient vary both $C_4$ factors and move all derivatives off the varied argument, writing
$$
                \delta_4 P=\int\alpha\wedge\delta C_4,\qquad
                P=\tfrac12\int\alpha\wedge C_4 .
$$
The coefficient $\alpha$ contains the spectator four-form. The [triple equation](oriented.md#the-two-tangent-operators) gives $\nabla\omega=\partial\alpha$ where $\omega$ has one vector argument. Thus $\partial\omega$ is a $\nabla$-closed point cochain in degree one, paired with a rank-two exterior tensor. By the result above,
$$
                      \partial\omega=\nabla\eta_3 .
$$
Then $\partial\eta_3$ is closed in vector degree zero, paired with a rank-one tensor. It vanishes. By the [translation bound](../current.md#integration-and-gradient-shifts) the spatial exterior complex is exact below degree five, since the five two-form factors alone suffice. Obtain
$$
       \eta_3=\partial\chi_2,\qquad
       \omega-\nabla\chi_2=\partial\lambda,\qquad
       \alpha-\nabla\lambda=\partial\chi_0 .
$$
It follows that $P$ is the transport boundary of $\tfrac12\int\lambda\wedge C_4$. Subtract the full boundary on the pair, retaining its metric-current completion. The remaining triple with a spectator four-form is closed in vector degree one and therefore a boundary by the point test with $p=3$. This last use of the point test allows both variations of the primitive. No identification of $\lambda$ with its symmetrized Euler derivative is required.
