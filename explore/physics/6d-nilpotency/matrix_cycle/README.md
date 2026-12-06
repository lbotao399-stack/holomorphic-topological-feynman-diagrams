# Six-dimensional nilpotency on a matrix cycle and a real rank-one probe

## The five-loop matrix element

Use the ordered operators of the [six-dimensional calculation](../REPORT.md). The two factors of the differential supply the common factor $i^2/(8\pi^3)^5$ at order $\hbar^5$. The entries below give the coefficients after removing this factor, including both signed Wick weights.

Take the fourteen successive matrix units $E_{12},E_{23},\ldots,E_{13,14},E_{14,1}$ in $\mathfrak{sl}_{14}$ with the trace pairing. Contract the first six with the input fields $g_1,g_2,b,b,b,b$, in this order, and multiply the six linear traces. Give the eight output ghost waves the remaining eight matrices and independent odd coefficients in cycle order. For their holomorphic momenta take

$$
(-1,-1,-4),\ (0,2,-3),\ (1,-2,0),\ (-1,1,5),\
(0,-3,1),\ (1,0,-1),\ (-1,3,-1),\ (0,-1,1).
$$

| Outer and inner loop orders | Ordered graph pair | Numerator over 5,643,509,760,000 |
|---|---|---:|
| 0, 5 | $Q_0$, G5.28 | −70,027,345,211 |
| 1, 4 | G1.1, G4.10 | 10,107,115,256 |
| 2, 3 | G2.2, G3.5 | −1,567,291,520 |
| 3, 2 | G3.5, G2.2 | 93,540,795,880 |
| 4, 1 | G4.10, G1.1 | −37,444,321,040 |
| 5, 0 | G5.28, $Q_0$ | 5,391,046,635 |
| Sum | | 0 |

All 148 ordered pairs enter the color calculation. The input contains no ghost, and every final field is a ghost. Consequently all six original letters must be consumed. The two operators differentiate seven letters in total, so precisely one inner output is consumed by the outer operator. Cutting that internal edge gives two ordinary rooted commutators. In their trace, a product of the fourteen distinct units is nonzero precisely in cyclic order, with trace one. For each cut, enumerate its initial position on the cycle and expand each commutator by $[X,Y]=XY-YX$. The two subtrees occupy complementary intervals. This enumerates each surviving matrix assignment once. The fixed left derivatives and the order of the eight odd output coefficients then give its component sign. Only the six graph pairs in the table survive. The same trace calculation applies after embedding the cycle in any $\mathfrak{sl}_N$ with $N\ge14$. [Ordered color and component calculation](colours.py)

## Integration on the path

Every surviving positive-loop graph is an alternating path. In the [path coordinates](../../../six-d-Q3/matrix_unit_channel.py), $A_0$ is its left endpoint source, $B_j$ is the individual middle source of box $j$, and $C$ is the right endpoint source. The conductance fraction is $w_j$ and the tail resistance fractions satisfy $0<s_{2j}<s_{1j}<1$. Write $u=1-s_{1j}$ and $v=1-s_{2j}$ within this box. The effective source $A_j$ and effective current $Y_j$ satisfy

$$
A_j=uA_{j-1}+vB_j,\qquad
Y_{j-1}=w_jY_j+A_j-A_{j-1}-B_j,\qquad Y_n=-C-A_n .
$$

In path order the spoke loads are $-Y_0$ and $-(1-w_j)Y_j$ for $1\le j\le n$. The two source columns of the local current Jacobian are $(1-w_j)A_{j-1}$ and $(1-w_j)B_j$. Its conductance column is the effective current. Subtracting the reduced current rows gives the product of the local determinants, by the tight chain reduction. With the sign fixed in the original edge order, the local factor before the graph orientation is

$$
(1-w_j)^2\det(A_{j-1},B_j,-Y_j).
$$

Here $\det$ takes the three covectors in the original ordered holomorphic coordinates. In increasing order from one through five loops, the complete native signs multiplying the products are $-1,-1,+1,-1,+1$. Four exact original-coordinate checks per graph compare the signed density and every spoke load with the grounded Laplacian. [Native orientation and current controls](path_integral.py)

To integrate, retain the moments of the incoming current at a fixed left source. At the right endpoint a requested monomial is evaluated at $Y_n=-C-A_n$. One box earlier, replace $Y_{j-1}$ by the displayed affine expression and multiply by the local determinant. For each power of $Y_j$, insert the corresponding already-integrated suffix moment evaluated at $A_j=uA_{j-1}+vB_j$. Each remaining monomial integrates by

$$
\int_0^1 dw\int_0^1dv\int_0^v du\,w^r u^s v^t
=\frac{1}{(r+1)(s+1)(s+t+2)}.
$$

For two positive-loop operators, first integrate the inner path with its attached source left as a three-component indeterminate. Evaluate this polynomial at the specified **outer spoke load inside the outer integral**. For an outer $Q_0$, the attached source is the sum of its two outgoing momenta. For an inner $Q_0$, only the outer kernel is integrated.

Keeping the first seven momenta above fixed, allow the eighth to be arbitrary. Each of the five determinant factors has degree at most one in that covector. In two columns its quadratic contribution has two proportional columns. Every transported source and every current is linear in the original sources with scalar ratio coefficients, so the same bound holds across the internal cut. The complete integral thus has total degree at most five in the three free components. Values on the 56 nonnegative integer triples of total degree at most five determine this polynomial. In the product binomial basis the evaluation matrix on this simplex is triangular with unit diagonal. All 56 coefficient sums vanish over the rationals. Direct integration at $(-5/3,7/4,11/5)$ also recovers each of the six individual polynomial values. A common linear map of all momenta multiplies every term by the fifth power of its determinant. [All coefficients, lower-order controls and direct rational values](order_five.json)

## A nonzero fourth-order $\mathfrak{su}(2)$ test

Use the real orthonormal basis $T_1,T_2,T_3$ with $[T_1,T_2]=T_3$ and cyclic permutations, as in the [original color engine](../comp.py). With its invariant inner product $\langle\, ,\,\rangle$, take the ordered insertion

$$
\langle T_1,b\rangle\,
\langle T_3,b\rangle\,
\langle T_3,\partial_1 b\rangle\,
\langle T_3,\partial_2 b\rangle\,
\langle T_3,\partial_3 c\rangle .
$$

The first external ghost is constant with color $T_3$. The next six ghosts carry the first six momenta above, respectively, and colors $T_1,T_3,T_3,T_3,T_3,T_3$. Extract their odd coefficients in this order.

At a bivalent output vertex with zero source, its two incident currents agree along the series path. Moving resistance from one edge to the other at fixed sum leaves every current unchanged. This gives a null tangent direction of the projective current Jacobian. Its density vanishes pointwise, also with any holomorphic current insertions. The [original-coordinate calculation](controls.py) checks every one of the 126 output choices through four loops, including the unchanged currents at two different resistance assignments.

Let $\iota_{T_3}$ differentiate the undifferentiated ghost in the constant $T_3$ direction. The zero-source identity gives $\{\iota_{T_3},\widehat Q_\Gamma\}=0$ for each positive-loop graph. The classical component rules give $\{\iota_{T_3},\widehat Q_0\}=[T_3,\,\cdot\,]$ on the elementary fields and their jets. The insertion above contains only a differentiated $c$. Thus the three positive-positive compositions vanish. In $\widehat Q_0\widehat Q_4$, the surviving rotation on the six waves replaces $T_1$ by $[T_3,T_1]=T_2$. In $\widehat Q_4\widehat Q_0$, commuting the ghost derivative through $\widehat Q_4$ gives a minus sign, and acting on the first input covector replaces $T_1$ by $[T_1,T_3]=-T_2$.

Of the 450 placements of the two transverse colors on the fifteen graphs, only the two opposite ends of G4.10 contribute. In path order the four Cartan spokes have loads $p_j$. Alternating their input assignments gives the determinant whose rows are $(1,p_{j,1},p_{j,2},p_{j,3})$. The path integration expands this determinant one row at a time. Each placement retains all $4!\,5!=2880$ input and output assignments. After division by $i^2/(8\pi^3)^4$, the five weighted compositions in increasing outer loop order are

$$
\left(\frac{275302052713}{156764160000},\,0,\,0,\,0,\,
-\frac{275302052713}{156764160000}\right).
$$

The two reflected placements each give half the displayed magnitude. Both endpoint color brackets are evaluated in the real basis. [Fourth-order calculation](su2_soft.py) · [Exact rational certificate](su2_soft.json)

## Replay

From this directory, use Python with NumPy, SymPy, NetworkX and python-flint.

~~~sh
python order_five.py
python su2_soft.py
python controls.py
~~~

The controls compare 19,056 ordered colors with direct matrix multiplication, all twenty surviving order-two integral arguments with the native series–parallel integrator, a four-current determinant with native integration, and G5.28 with the historical five-loop period. They also enumerate the 17,376 potential original-$c$ spectator histories in the earlier $\mathfrak{so}(5)$ fourth-order auxiliary test. Every coefficient vanishes before color evaluation. A separate color tensor with a genuine surviving spectator gives $0,1,2$ when its original vector is multiplied by $0,1,2$.
