# Internal positions on the four-plus-two split

For the plane Lie algebra $L$ at weight 74, relative to $E=-pq$, the [bound of 7077](../plane-thirteen-descent/) improves to
$$
                          \dim H^{13}(L,E)_{74}\le6903 .
$$
In the last homogeneous six-argument term with four tails, the projection onto $F_{42}$ has dimension at most $408$. The previous bound of $582$ used only the associated internal degrees. We retain their coupling.

## The two centers

On $F_{42}$ the two entries of the pair have opposite moment variables. Its full collision has positive even moment degree $41-v$, so the four-label degree $v$ is odd, $1\le v\le39$. Use the [first active degree](../plane-witt-mark.md#the-first-active-degree) for the four-label collision. In internal degree $d$ its coefficients are alternating distributions of normal order $\ell=3-d$ in the centered variables $X_i$, with moment degree $v-3$ in $u_i$. Negative degrees give zero. Thus the coefficients are the [active kernels](../plane-thirteen-bound/#six-transverse-arguments-and-five-tails) on four labels. Their dimensions are the [four-label multiplicities](../plane-witt-blocks.md#the-full-collision-and-the-witt-ranks) at $(d,v)$.

Take the mean of the first four positions as center. Write $x_i$ for the four centered positions, $x$ for the relative pair position and $P_h=\sum_{i=1}^4 x_i^h$. Let $a$ be the exponent of $x$, and $T$ the strictly increasing tuple of four tail exponents. The [positive Witt degree and exponent parameter](../plane-thirteen-bound/#collision-multiplicities) in degree thirteen are
$$
                         q_0=0,\qquad D=9+d=12-\ell .
$$
The columns have $a+\sum_{t\in T} t=D$. For a necessary condition we use the rows of $e_j$ for $j=1,2$ only, with the exponent sum reduced by $j$.

## Equations

Use the [centered action](../plane-thirteen-bound/#the-two-transverse-bracket) on the four-label distributions. On the internal positions use $6P_j$ in place of $5P_j$. Four copies arise from the four tails and two from the interaction with the pair. The pair coefficient in the [position action](../plane-witt.md#separating-the-positions) is $3+41-v$. Its divided differences have multiplicity eight with the four-label center and two with each tail. This gives the following additional shifts on the input of the cochain, with exterior signs on $T$:
$$
\begin{array}{c|c}
 \text{shift}&\text{coefficient}\\\hline
 a\mapsto a+j & a+16-(j+1)(2+41-v)\\
 t\mapsto t+j & t+j+7\\
 (a,t)\mapsto (a+1,t+1)\quad(j=2)& 2\\
 a\mapsto a-1& -aP_{j+1}/4\\
 t\mapsto t-1& -tP_{j+1}/4 .
\end{array}
$$
The last two terms differentiate the change of center. The only other possible intermediate power sum in these two equations is $P_1=0$.

The [calculation](check.py) solves the active equations modulo 251 and verifies the internal actions on all resulting columns. The [ranks](check.log) give the following upper bounds on nullity in order of increasing $v$:
$$
  0,0,0,2,2,4,6,8,10,14,16,20,24,28,32,38,42,48,54,60 .
$$
The active dimensions agree in characteristic zero by the character formula. Hence we may lift the normalized free coordinates via the same invertible minors, and each computed Witt rank is a lower bound over the rationals. There are no positive Witt primitives in degree $-1$. The [two-center projection argument](../plane-thirteen-bound/#singleton-maps-at-four-and-five-tails) only requires an upper bound on the split cohomology. Therefore the resulting bound on the plane factor is
$$
                    7077-582+408=6903 .
$$

Run with Python, NumPy and python-flint.
~~~sh
python3 -IB check.py | cmp - check.log
~~~
