# Removing the coefficient with four field strengths

At determinant order five, with six positive vector jets and four closed two-forms, the integrated $d_0$ cohomology vanishes. In particular the [closed coefficient](../quartic.md) is
$$
                         A'_4=d_0 Z_4 .
$$
This result concerns every polynomial input at these degrees. Its application to power seven requires a single choice removing $A_0,A_2$.

## The three nonzero vector excesses

Use [strict vector orders](../quartic.md#strict-vector-orders). The vector excess $e$ is the sum of the vector Taylor orders minus the number of vectors. The four forms have $17-e$ derivatives in addition to those defining the field strengths. Thus $6\le e\le17$ at six vectors. The first differential is the strict vector bracket at fixed $e$. On its cohomology the next differential is the action of a quadratic vector field on the form coefficients, increasing $e$ by one.

The [bracket calculation](bracket.md) and [coadjoint calculation](coadjoint.md) give the middle column below. The two ranks are for the [quadratic action](transport.md), from five vectors at $e-1$ and to seven at $e+1$ respectively.

| $e$ | Incoming rank | Six-vector dimension | Outgoing rank |
|---:|---:|---:|---:|
| 6 | 1537 | 7862 | 6325 |
| 7 | 1 | 189 | 188 |
| 8 | 0 | 3 | 3 |
| 9 through 17 | 0 | 0 | 0 |

In each row the ranks add to the middle dimension. The filtration is finite. Equivalently, for the lowest excess of a closed input subtract the differential of a five-vector representative of its incoming class. At the same excess the difference is a strict bracket boundary. Subtract that boundary with its full transport terms. This raises the least excess. Ending after excess seventeen gives a polynomial primitive. The comparison in [strict vector orders](../quartic.md#strict-vector-orders) adds back the initial positive-jet primitive.

## The change of the physical equation

Use the [same lower solution and power-fourteen coefficient](../through-seven.md#the-physical-equations), with $Q=d_0+d_2$. Assume
$$
 A_0=d_0Z_0,\qquad A_2=d_2Z_0+d_0Z_2.
$$
First flow by $-t^7(Z_0+Z_2)$. Then $A'=A-Q(Z_0+Z_2)$, so $A'_4=A_4-d_2Z_2$ is closed, $A'_6=A_6$ and $A'_8=A_8$. The result above allows a second flow by $-t^7 Z_4$. It gives
$$
 A''_0=A''_2=A''_4=0,\qquad
 A''_6=A_6-d_2Z_4,\qquad A''_8=A_8,\qquad A''_{10}=A_{10}.
$$
In particular $d_0 A''_6=0$. These are [flows of the full defect](../../wall/branch.md#changing-the-representative). The lower even components through power twelve stay fixed.

For an input $A$ and generator $-t^7Z$ the tree at powers seven and seven contributes
$$
 \frac{2^{32}\pi^{20}}{6}\,\Delta Y=\{A-\tfrac12 QZ,Z\}.
$$
Indeed the power-seven input during the flow is $A-sQZ$ at flow parameter $s$, and $\lambda u^2=-2^{32}\pi^{20}t^{14}/6$. Every loop costs at least six further powers. At power fourteen it would need an additional odd input of power at most one. The two successive changes give
$$
\begin{aligned}
 \frac{2^{32}\pi^{20}}6(Y''_1-Y_1)
 &=\tfrac12\{A_0,Z_2\}+\tfrac12\{A_2,Z_0\},\\
 \frac{2^{32}\pi^{20}}6(Y''_3-Y_3)
 &=\tfrac12\{A_2,Z_2\}+\{A_4-\tfrac12d_2Z_2,Z_0\},\\
 \frac{2^{32}\pi^{20}}6(Y''_5-Y_5)
 &=\{A_4-\tfrac12d_2Z_2,Z_2\}+\{A_6,Z_0\},\\
 \frac{2^{32}\pi^{20}}6(Y''_7-Y_7)
 &=\{A_6,Z_2\}+\{A_8,Z_0\}+\tfrac12\{A'_4,Z_4\}.
\end{aligned}
$$
The second flow first changes count seven. At this count the original pair is
$$
 2\{A_0,A_8\}+2\{A_2,A_6\}+\{A_4,A_4\}.
$$
After the first flow it equals
$$
 \{A_4,A_4\}-2\{A_4,d_2Z_2\}+\{d_2Z_2,d_2Z_2\}=\{A'_4,A'_4\}.
$$
The second flow gives $d_0\{A'_4,Z_4\}=-\{A'_4,A'_4\}$. Hence the same interaction satisfies
$$
\begin{aligned}
 d_0Y''_1+(R_7)_1&=0,\\
 d_0Y''_3+d_2Y''_1+(R_7)_3&=0,\\
 d_0Y''_5+d_2Y''_3+(R_7)_5&=0,\\
 d_0Y''_7+d_2Y''_5+(R_7)_7&=0 .
\end{aligned}
$$

At count nine the algebraic change, whenever that component is available, is
$$
 \frac{2^{32}\pi^{20}}6(Y''_9-Y_9)
   =\{A_8,Z_2\}+\{A_{10},Z_0\}
     +\{A_6-\tfrac12 d_2Z_4,Z_4\}.
$$
The first flow changes the pair at nine from
$2(\{A_0,A_{10}\}+\{A_2,A_8\}+\{A_4,A_6\})$
to $2\{A'_4,A_6\}$. The second removes it, since
$$
 d_0\{A_6-\tfrac12d_2Z_4,Z_4\}
 +\tfrac12d_2\{A'_4,Z_4\}=-\{A'_4,A_6\}.
$$
At this stage the earliest remaining square is $\{A''_6,A''_6\}$ at count eleven. The [next primitive](../sextic/#the-physical-interaction) removes it and every higher square. Obtaining $Y_9$ itself requires the determinant-eleven equation at power fourteen. No ninth-count existence follows from the pair calculation.

## Replay

Use Python with NumPy and python-flint, and a C++20 compiler. The [coefficient test](flow.py) checks the power-fourteen terms by integrating the three velocities separately. The [driver](replay.py) compares the generated calculations with the recorded ranks. The shorter command verifies the transcript arithmetic without recomputing the matrices.

~~~sh
python3 -IB flow.py | cmp - flow.log
python3 -IB replay.py --check
python3 -IB replay.py
~~~
