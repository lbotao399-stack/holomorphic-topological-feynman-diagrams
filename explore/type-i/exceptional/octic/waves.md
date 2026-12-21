# Reading the primitive coefficient on ten gauge waves

Use the [level-two disk](README.md) with the coefficient of $B_{0,2}$ taken on the left. First take **one** exceptional factor. On disjoint triples of axes in its sixteen-dimensional rotation subalgebra use the two copies of
$$
 T=E_{12}-E_{21},\qquad Y=E_{13}-E_{31},\qquad Z=E_{32}-E_{23}.
$$
Here $E_{ij}$ are matrix units in the respective three-plane. Subscripts $1,2$ on $T,Y,Z$ label those planes. In each triple $[T,Y]=Z$, $[Y,Z]=T$, $[Z,T]=Y$. The two triples commute. Write $e^1,\ldots,e^5$ for the coordinate covectors in volume order.

| Slots | Momentum | Gauge colour |
|---|---|---|
| 0 | $-(e^1+e^2+e^3+e^4+e^5)$ | $T_1$ |
| $1\le j<r$ | $e^j$ | $T_1$ |
| $r\le j\le5$ | $e^j$ | $T_2$ |
| 6 through 9 | zero | $Y_1,Z_1,Y_2,Z_2$ in order |

Take $1\le r\le5$. Denote the degree-eight polynomial on $xT_1+yT_2$ by $P(x,y)$. For the gauge slots take full signed polarization without division. The disk value is
$$
                \frac{[x^{r+1}y^{7-r}]P(x,y)}{36\binom8{r+1}} .
$$

Indeed the five derivatives must use five distinct slots among the first six. Omitting $j$ gives the sign $(-1)^j$ from the determinant, canceled by bringing that spectator forward. The two brackets each give $[Y,Z]=T$, with both orders included in $A^2$. Interchanging the two brackets costs no sign. Each of these six spectator contributions thus gives $5!\cdot 2/86400=1/360$ times the polarized tensor at $r+1$ and $7-r$ identical arguments.

With spectator $Y_1$ the omitted momentum must be on a $T_1$, in $r$ ways. The bracket $[T_1,Z_1]=-Y_1$ cancels the residual slot sign after including the momentum determinant. Explicitly the slot order is $(6,\text{five derivatives},j,7,8,9)$ with sign $(-1)^{j+1}$. For spectator $Z_1$ the adjacent interchange reverses both signs. The second plane is identical with $6-r$ choices. A symmetric invariant restricted to either rotation algebra depends on the squared Euclidean norm. Replacing two of its $r+1$ identical inputs by two copies of a perpendicular unit rotation multiplies the polarization by
$$
                \frac{(r+1)/2}{\binom{r+1}2}=\frac1r
$$
when $r$ is odd, and all the coefficients vanish for even $r$. Thus each of the four additional spectators gives the same value. This proves the divisor 36.

For one factor the two Cartan coordinates of the compact rotations are $\mathrm i x,\mathrm i y$, where $\mathrm i^2=-1$. On these coordinates the fourth power of the quadratic is $(x^2+y^2)^4$. In the adjoint octic the mixed moment of either even split is the sum of $4$ from the roots on these two axes and $128/2^8$ from the spin weights. Hence
$$
 \begin{array}{c|cc}
     &r=1&r=3\\ \hline
 a_i^4 &4/(36\cdot28)=1/252 &6/(36\cdot70)=1/420\\
 P_8 & (4+1/2)/36=1/8 &(4+1/2)/36=1/8
 \end{array}
$$
The two rows give respectively $0,1$ under the linear functional $20$ times the second reading minus $12$ times the first.

For comparison take the triples in **opposite** factors. Only the mixed terms remain. For the [mixed adjoint tensor product](../descent.md) the two readings are
$$
          \frac{(-60)(-30)}{36}=50,\qquad
          \frac{36\cdot36}{36}=36.
$$
Together with tests confined to each factor, the three splits $r=1,3,5$ across factors measure all seven colour coefficients, with one measurement of each mixed monomial. The readings refer to the prescribed first disk. Adding an integrated marked variation can change the product coefficients.

For the [Fourier tensors](index.md) the first values follow directly.

| Rotation triples | $r$ | $q^0$ | $q^1$ | $q^2$ | $q^3$ |
|---|---:|---:|---:|---:|---:|
| Same factor | 1 | $1/8$ | 50 | 5790 | 231480 |
| Same factor | 3 | $1/8$ | 42 | 3582 | 139224 |
| Opposite factors | 1 | 0 | 50 | 5700 | 231000 |
| Opposite factors | 3 | 0 | 36 | 3456 | 138672 |

[Signed slot replay](waves.py), [results](waves.log) and [ordered noncommuting check of the first mixed reading](../review/degree5/ten.py).
