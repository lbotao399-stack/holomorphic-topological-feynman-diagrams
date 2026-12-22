# Cubic shear compatibility on eighteen gauge letters

In the [one-vector calculation](scalar-one.md), use eighteen scalar arguments, determinant order seven and $35+j$ derivatives at vector degree $j$. The integrated $d_X$ cohomology in degree one vanishes on each of the following ordinary colour types, with the transposed type used on the kinematic slots,
$$
 \begin{gathered}
 (a,b,2),\quad(a,b,1,1),\qquad a+b=16,\quad 8\le a\le12,\quad a\ge b,\\
 (12,3,3),\qquad (12,3,2,1),\qquad (12,2,2,2).
 \end{gathered}
$$

## The four-coordinate frame

Remove a corner of the first row, including when the first two rows are equal, in which case remove it from the second row. The resulting seventeen-letter type fails the [quadratic test](straighten.md). Indeed remove another corner outside the first four columns. The number of slots left after using four functions as coordinates is six, but the first two columns of the required horizontal shape have combined size eight. Thus one can allow the eighteenth scalar arbitrary jets by the scalar exact sequence in [the one-vector argument](scalar-one.md#reduction-to-the-stabilizer). Integrate by parts off it. Use the same moving frame and linear shear reduction as there.

There are now seven residual scalar slots. In order as listed the horizontal shapes $\sigma$ of the momentum and shear indices are
$$
 (5,5,4,4),\quad (5,5,5,3),\quad
 (6,4,4,4),\quad (6,5,4,3),\quad (6,6,3,3).
$$
Write $u_i$ for a horizontal momentum, $v_i$ for a vertical one and
$$
 D_k(a)=\sum_{i=1}^7 v_i(a\cdot\partial_{u_i})^k
$$
for the degree-$k$ shear in direction $a$. Here the dot denotes directional differentiation. After eliminating linear shears use the independent slot space $E=\{x:\sum_i v_i x_i=0\}$ of dimension six. The quadratic metric is $\sum_i v_i x_i y_i$, nondegenerate over the rational function field of the $v_i$. A one-cocycle consists of polynomials $A_k(a)$ of degree $k$ in the shear direction, $k\ge2$, satisfying
$$
                  D_l(b) A_k(a)=D_k(a) A_l(b) .
$$
Its vertical momentum degree is eight. A primitive has vertical degree seven. Work first over the rational function field, adjoining an orthonormal frame when needed.

## The quadratic part

The quadratic cocycle has a primitive. Here are details of the elementary bound used for this statement. In dimension $d$ let $u_{ij}$ be ordinary coordinates on the matrix of momenta in an orthonormal slot basis, $i=1,\ldots,d$ the slot and $j$ the horizontal direction. In the factorial pairing on polynomials the operators $\Delta_{jk}=\sum_i\partial_{u_{ij}}\partial_{u_{ik}}$ are adjoint to multiplication by $g_{jk}=\sum_i u_{ij}u_{ik}$. Use the induced symmetric-tensor metric on the quadratic ghost. On a symmetric ghost coefficient $C_{jk}$ the Koszul Laplacian, up to a common positive scalar, is
$$
 \sum_{l,m} g_{lm}\Delta_{lm} C_{jk}
      +\sum_{l,m}[\Delta_{jk},g_{lm}] C_{lm}.
$$
The sums are over all ordered horizontal labels. The first term is positive semidefinite. In the second term the constant is $2d$ and the four first-order terms give twice the sum of the transpositions between the two ghost indices and all momentum indices. This follows by differentiating the two linear factors in $g_{lm}$ and using symmetry of $C$. On a momentum shape $\tau$ coupled with the symmetric ghost to $\sigma$ the resulting second term is
$$
                2\big(d+c(\sigma)-c(\tau)-1\big),
 \qquad c(\lambda)=\sum_{(i,j)\in\lambda}(j-i),
$$
where $i,j$ number rows and columns. Indeed the sum of all transpositions acts on a Young type by its sum of box contents. The two boxes of $\sigma/\tau$ occupy different columns by the symmetric Pieri rule. Their contents sum to at least $-3$ for the five listed shapes, the smallest possibility being columns two and three of row four. Thus the displayed operator is positive for $d=6$. This proves exactness over the rationals by scalar extension.

Subtract the boundary of this primitive for all $k$, leaving $A_2=0$. In fact its coefficients in the original $u_i$ are polynomial in $v$. Uniqueness follows because a harmonic of shape $\sigma$ would violate the two-column inequality in dimension six. The solution is therefore rational. A leading coefficient at a pole would be a linear and quadratic invariant at a generic point of an irreducible divisor. The linear slot space still has dimension six, and the restricted metric has radical of dimension at most one, by the [divisor argument](scalar-one.md#polynomiality). For a one-dimensional radical remove its slots by branching, hence remove at most one horizontal strip from $\sigma$. The remaining shape has three rows of length at least three by interlacing. Its first two columns have combined size at least six, impossible for a harmonic on the remaining five-dimensional space. Thus there are no poles, and the new $A_k$ still have vertical degree eight.

## The cubic compatibility equation

Now every $A_k$ is harmonic in its momentum slots, since the quadratic component is zero. Its momentum shape $\lambda$ is obtained by removing a horizontal strip of length $k$ from $\sigma$. By interlacing its first three rows have length at least three. Hence the two-column bound forces $\lambda_4=0$. In particular $A_3$ is zero if $\sigma_4=4$. Otherwise the only possible shape at $k=3$ is $\lambda=(\sigma_1,\sigma_2,\sigma_3)$.

In this latter case the equation on two cubics forces the stronger identity
$$
                              D_3(b) A_3(a)=0 .
$$
Indeed the expression is symmetric in two triples of indices, called the first and second triple. The two triples are exchanged by the cocycle equation. Project the remaining horizontal momentum indices to any shape $\mu$. Together with the second triple they have shape $\lambda$, since the cubic derivative merely separates three indices of the momentum polynomial and contracts their slot labels. Together with both triples they have shape $\sigma$. These statements hold simultaneously by nesting the symmetric groups. Use a permutation-invariant positive definite inner product on the horizontal index tensors.

Write $M$ for the sum of transpositions of one index from the first triple and one from the second. The sum coupling the first triple to all other indices has eigenvalue $c(\sigma)-c(\lambda)-3$. The sum coupling the second triple to the remaining momentum indices has eigenvalue $c(\lambda)-c(\mu)-3$. By exchange symmetry their normalized expectation values differ by the expectation of $M$. Thus on a nonzero coefficient it is
$$
             \langle M\rangle=c(\sigma)-c(\lambda)
                      -\big(c(\lambda)-c(\mu)\big)\le -6-(-3)=-3 .
$$
The first three boxes form the fourth row. The other three boxes occupy different columns in rows at most three. On the other hand the symmetric square of the symmetric cube has shapes $(6)$ and $(4,2)$ by the two-row Pieri rule and exchange parity. On those types $M$ has eigenvalues $15-6=9$ and $5-6=-1$, a contradiction.

The [cubic test](cubic.md#complementary-columns) kills every six-dimensional harmonic with at least four columns of height three annihilated by all the cubic shears. For the other shapes we will use the following two assertions.
1. A harmonic killed by the cubics over generic $v$, of any shape containing $(5,4,3)$ or $(5,5,2)$, is zero.
2. A harmonic of shape $(6,3,3)$ killed by the cubics and polynomial of degree eight in $v$ is zero.

These kill $A_3$. For the third-row length three case here its shape is $(6,6,3)$, covered by the first assertion. Now the cocycle condition kills the cubic derivatives of every remaining $A_k$. All their possible shapes have third row at least three and first row at least four. For the two shapes with fourth row four, the third row must be at least four. In the remaining cases the shapes of third row three all contain $(5,4,3)$ except $(6,3,3)$ itself, as follows directly by interlacing with $\sigma$. The second assertion applies to that last term since projection to horizontal types uses constant coefficients. Thus all residual components vanish. This proves the stated degree-one result assuming the two assertions.

## Harmonics and a pencil of vertical momenta

It suffices in the first assertion to test the two minimal shapes. Indeed the harmonic and cubic equations commute with all horizontal derivatives on the momenta, and their kernels are invariant under horizontal linear changes. A nonzero solution in a Young type would give a nonzero solution on every type obtained by removing a corner. To see this, separate one tensor factor by differentiating, allowing all its momentum and slot components. A nonzero copy contains each branching summand on the remaining horizontal indices. Projecting there and choosing a component gives the claim.

Here are details of an [integer calculation](descendant.cpp) for the two assertions. In the three-row isotype $(a,b,c)$ with $c>0$ the space of highest horizontal polynomials harmonic in the six-dimensional slot space has dimension
$$
   \frac{(p^2-q^2)(q^2-r^2)(p^2-r^2)}{6},
                    \qquad (p,q,r)=(a+2,b+1,c).
$$
This is the [orthogonal dimension formula](cubic.md#the-doubled-cubic-test) with both determinant-conjugate summands. Take any three mutually orthogonal isotropic vectors in $E$ and use them as columns of a seven-by-three matrix $W$. For the first three horizontal rows $x,y,z$, use the leading minors of the matrix with rows $xW,yW,zW$, denoted by $L_1,L_2,L_3$. The columns in the replay are the polynomials
$$
                       L_1^{a-b}L_2^{b-c}L_3^c .
$$
They are highest by the nested minors and harmonic by isotropy. A cubic row takes the coefficient of $t^3$ after shifting the three entries of one slot by $t$ times a chosen triple, and sums these rows with weights $v_i$. Each minor is affine in the shift. Division by the common $3!$ does not affect rank.

Use reduction modulo $127$. The replay constructs a basis of $E$ with metric $(1,1,1,-1,-1,-1)$ at split specializations by ordinary orthogonalization. Within it take the two blocks $I+A,I-A$ for a skew three-by-three matrix $A$, with arbitrary changes of the three generators and also one ambient reflection. The signs give isotropy. Every such frame lifts in characteristic zero. Concretely lift the chosen integer values of the $v_i$ and use orthogonalization over the $127$-adic integers, lifting each chosen square root of a unit by the simple-root criterion. All divisions are by units and the split frame and the columns therefore lift with the same reductions. This suffices to certify generic ranks of polynomial systems over the rationals.

The [replay](descendant.log) gives ranks $2560$ and $3120$ on $(5,4,3)$ and $(5,5,2)$, the full dimensions. For $(6,3,3)$ it uses ten parameter values on one affine line in the seven vertical momenta. At each, the cubic rows have rank $3079$ out of $3080$. A vector of coefficients in their kernel is found by back substitution and checked against every original row. On sixteen further **common** evaluations of the polynomials themselves the ten resulting vectors have rank ten.

To spell out the lift, adjoining any nonzero such evaluation to the cubic rows at a given parameter certifies that the tested columns span the full space of dimension $3080$. If at any point the generic cubic rank is $3080$, the result follows. Otherwise the selected independent cubic rows leave a unique harmonic line. The additional evaluations of this line are determined projectively by minors. Their ten-dimensional span therefore lifts as well. These are open conditions in the affine line parameters with the ten chosen parameter values kept fixed. One may use any rational local basis of the harmonic spaces, obtained by solving the linear and quadratic conditions at constant rank. Thus a generic affine line has the same ten-dimensional span. A nonzero polynomial solution of degree eight in $v$ would give ten nonzero vectors on a generic such line, spanning at most nine dimensions by polynomial interpolation. This contradiction proves the second assertion.

Compile with C++17 and compare the output to [descendant.log](descendant.log). Only integer arithmetic is used. The optional vectorized dot products use the same summands as the scalar calculation.

## The three taller colour shapes

The same degree-one vanishing holds in three further types. Remove one box from their first row in the scalar exact sequence. The corresponding slot dimensions and horizontal shapes are
$$
\begin{array}{c|c|c}
 \text{colour shape}&d&\sigma\\ \hline
 (10,3,1^5)&4&(6,5,5)\\
 (10,2,2,1^4)&4&(6,6,4)\\
 (11,3,1^4)&5&(6,5,5,1).
\end{array}
$$
The scalar kernel is zero by removing another box in the first row and testing the first two columns in dimension $d-1$. Their combined heights are respectively six, six and seven. The same frame comparison therefore applies.

The lower bound on $d+c(\sigma)-c(\tau)-1$ for a removed horizontal two-strip is positive. In the first two cases the sum of removed contents is at least one, and in the third it is at least $-1$. Thus one can again remove the quadratic component. At a possible pole the shapes on the remaining $d-1$ slots, after deleting one horizontal strip, have first two rows of length at least four in dimension three. In dimension four the first three rows have lengths at least $5,5,1$. Both violate the two-column condition. The quadratic primitive is polynomial.

In dimension four any harmonic remainder has just two rows, each of length at least four. It requires a strip of length at least four to remove the last row. In dimension five a harmonic remainder has first two rows of lengths at least five. It has no fourth row and the third row has length at most one, so its removed strip has length at least five. Thus $A_3=0$ in all three cases, forcing the cubic shears to annihilate every remaining coefficient. The [complementary-column test](cubic.md#complementary-columns) excludes all these dimension-four terms.

In dimension five it remains to test shape $(5,5)$ by the corner-removal argument. The orthogonal dimension is $13\cdot11\cdot12/6=286$ by the type $B_2$ dimension formula. In the [normalized shear limit](cubic.md#normalized-equations) use the metric with signs $(1,1,-1,-1,1)$ and cubic weights $1,2,3,4,5$ in order. Indeed for signs $\epsilon_i$ take $v_i=\epsilon_i/(i+1)^2$ for $0\le i<5$ and let the sixth vertical momentum tend to infinity. In the surviving variables use the slot rescaling $\epsilon_i(i+1)$ for each directional derivative. This gives the indicated metric and cubic weights.

Write $v$ for a two-entry row, $A$ for a two-by-two skew matrix, and $B=v^{\mathsf T}v+A$. The five-by-two matrix $W$ with successive row blocks $I-B,I+B,2v$ has isotropic columns for that metric. On the first two horizontal momentum rows $x,y$ take $\det(xW,yW)^5$. The coefficient of its cubic derivative in $y$, divided by the nonzero binomial and factorial factors, is
$$
 \det(xW,yW)^2\sum_{i=0}^4(i+1)\det(xW,W_i)^3,
$$
where $W_i$ is the row of index $i$ starting at zero. The [finite test](height.cpp) evaluates this polynomial modulo $1009$. Its [rank](height.log) is $286$, proving injectivity at generic weights. This removes all three remaining types. Compile the additional test with C++17.
