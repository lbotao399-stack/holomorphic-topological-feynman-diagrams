# The four-current test at one quadratic

Take the quadratic restriction $G$ in the [scalar transport calculation](lattice.md#the-one-quadratic-equation). The passive spatial type $\lambda$ includes the constant currents. Its width is at most four. The other four slots are closed two-form jets of positive additional order, polarized by $p_j\wedge\varepsilon_j$ with momenta $p_j$ and potential covectors $\varepsilon_j$ modulo $p_j$. Work in the spatial determinant of exponent nine. For any commuting divergence-free quadratics $X,Y$ assume
$$
                 \mathcal L_XG(Y)-\mathcal L_YG(X)=0                \tag{1}
$$
after retaining terms of degree at least two in each momentum. Here $\mathcal L$ is transport on the four two-form slots. Then $G=0$.

## Frame and degrees

As in the [triangular action](../eleven-six/#a-quadratic-with-triangular-action), split the complementary type $(9-\lambda_5,\ldots,9-\lambda_1)$ into a determinant of exponent $n=9-\lambda_1\ge5$ and auxiliary vector slots by subtracting $n$ from each row. One may first use unrestricted auxiliary vectors, with the Young projection on the coefficient. At a generic ordered frame take $p_j=e^j$ for $1\le j\le4$, using a basis $(e_i)^a$ and its dual $(e^i)_a$. The directions one through four will be called horizontal. Write $z^i=(e^i)_a z^a$. Each quadratic is evaluated as a polynomial vector field. Frame covariance uses the determinant power $n$, the frame action on vectors and its inverse on covectors. In particular there must be at least $n$ fifth covector labels among the potentials and lower quadratic labels, since no row has fifth component.

Test first
$$
                          Y=(z^5)^2 e_j
$$
for horizontal $j$. At most one potential can be horizontal. Choose two distinct horizontal directions $i,k$ avoiding $j$ and the horizontal potential label, if present. When that label equals $j$, also avoid the row of that potential. These choices exclude at most two directions. Put
$$
                     X=z^i z^k e_k-\tfrac12(z^i)^2e_i .
$$
The two quadratics commute and have zero divergence. The other necessary test is $Y=z^5z^j e_l$ for distinct horizontal $j,l$. Here all four potentials are vertical, and $i,k$ can avoid $j,l$. These tests also apply when the fifth count forces the value itself to be zero.

In (1) rescale each of the four horizontal rows independently at this frame. In both tests the number of lower horizontal labels supplied by $X,Y$ and the potentials together is at most three. The output and auxiliary vector labels can only increase the required momentum degrees. Thus each nonzero component of the equation at the frame has degree at least $n-3\ge2$ in **each** row. The projection in (1) has removed none of these equations.

## The two actions

For $Y=(z^5)^2 e_j$ the Hessian term of $\mathcal L_YG(X)$ varies the $j$th row along $e^5$. This shear fixes $X$, since both its lower labels avoid $j$ and its outputs are horizontal. With $X$ unchanged at most four fifth covectors are then available, too few. In the [potential correction](../eleven-cycle/#five-independent-momenta) the input polarization must have component $j$. It is replaced by a fifth covector and the momentum in that same slot is varied along $e^5$. The row choice above makes this shear fix $X$ again. Hence this term also vanishes. For $Y=z^5z^j e_l$ both changes to row $l$ fix $X$ and there is no potential correction. Thus $\mathcal L_X G(Y)=0$ on the tested arrays.

For this last action there are no potential corrections, since the potential components $i,k$ are zero. Both horizontal frame changes fix the inserted field $Y$ and the potentials. Let $\mu_i$ equal $n$ plus the number of auxiliary vector entries $e_i$. At the frame the pure square in $X$ contributes
$$
                          -\tfrac12\mu_i(\mu_i-1)G(Y).
$$
Indeed varying row $i$ along itself differentiates a power of degree $\mu_i$ twice. The mixed term uses row $k$ and replaces an auxiliary vector label $i$ by $k$. Each resulting array has strictly fewer labels $i$. Therefore induction on their number gives $G(Y)=0$, since the displayed diagonal is nonzero. This induction works for each choice of the inserted field, potential labels and admissible $i,k$.

The shear fixing the momentum frame and sending $e^5$ to $e^5+t e^j$ sends $e_j$ to $e_j-t e_5$. Differentiate the already vanishing square test. The changes on auxiliary vectors and potentials multiply a square test again. Hence $G$ vanishes on
$$
                         2z^5 z^j e_j-(z^5)^2 e_5 .
$$
These and the earlier tests span every trace-free weight with strictly more fifth lower labels than fifth upper labels. All other weights, including $z^5 z^j e_5$ combined with a horizontal trace correction, cannot reach $n$. Equivariance and density of the four-row frame prove (1) detects the whole coefficient.
