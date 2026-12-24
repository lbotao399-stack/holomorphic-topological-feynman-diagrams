# The two endpoint corrections at determinant ten

In the [comparison cone](bundle.md#comparison-in-degree-eighteen), put $q=20-h$ at $h$ positive vector arguments. The excessive species in the shifted kernel give zero at this degree. The extra one-row quotient in the extension of family $A$ gives zero at $q-1$. Both assertions use the total comparison with transport, including arbitrary closed-current jets. They hold for ordered spinors.

## First ends

Use the [excessive species filtration](extras.md#two-arbitrary-two-form-jets) and the [one-row quotient](currents.md#the-one-row-correction-in-family-a), respectively. Let $p$ be the path count, $b$ the contracting spin, $f$ the first endpoint weight before resolving the ordinary lowering, $Q$ the gauge count before subtracting shifts, and $j$ the odd cochain degree in the second case. The two rows have
$$
\begin{array}{c|ccc}
 &Q&f&p\\ \hline
 \text{excessive species}&22-h&f\ge18& f-b\\
 \text{extra one-row quotient}&21-h&18+j&18+j-b .
\end{array}
$$
Indeed the first row uses resolution degree one and one cone shift. The second uses resolution degree $2+j$ and cochain degree $j$. In both cases resolve the ordinary highest quotient by the lowering $1\to2$, of chain degree $k=0,1$. With $s$ two-forms $D$ and $r$ four-forms $C_4$ put $q_c=2s+4r$. The open words contain $Q+k-q_c$ letters. Let $x,y,z$ count the exterior singleton columns $11,12,22$ and $M$ the longer paths. Each longer path has at most two first ends and at most its length minus one. Thus
$$
 \begin{aligned}
 18+k\le f+k&\le Q+k-q_c+x-z-M,\\
 f+k&\le2x+y+2M\le15+2M .
 \end{aligned}
$$
In particular $M\ge2$, and
$$
 \begin{array}{c|cc}
 &z+M\ \text{at most}& b\ \text{at least}\\ \hline
 \text{excessive species}&9-h-q_c&h+q_c-1\\
 \text{extra one-row quotient}&8-h-q_c-j&h+q_c+2j .
 \end{array}
$$
The last column follows from $p=x+y+z+M$ and $x+y\le10$. There is no term at $h\ge8$.

Use the [passive weight test](../twelve/transport.md#one-further-row-of-the-marked-vector-calculation) with the spatial type $\mu$ of the coefficient and signed vector weight $\lambda=(10-\mu_5,\ldots,10-\mu_1)$. Linear cohomology only subtracts degrees $3,5,7$ in this range. At strict degrees zero through four only the quadratic row is possible. At five every higher row has $\lambda_2\le2$. The maxima of $\lambda_3$ on the [quadratic rows](ten-extra.log) in degrees zero through five are $0,0,0,1,2,3$.

For the comparison at the tested position we need $b\ge2$. Only $q_c=0$ at $h=0,1,2$ and $q_c=2$ at $h=0$ require a check. In the former cases, before three momentum strips one needs width $\mu_4\ge10,10,8$ respectively, while the three singleton columns and longer paths supply at most $3+M$. In the latter case, allowing a potential box and a fourth strip for $D$ gives $4+M\ge\mu_5=10$. Now $p\le Q+k-q_c-M$ gives $b\ge M+h+q_c-5\ge2$ in every remaining case.

## Two binary lines

At fixed lowering degree and fixed columns other than $22$, use the two projective lines of the preceding calculations. Their line bundles in the same order as the two cases above are
$$
    \mathcal O(2p-18,-2b-2),\qquad
    \mathcal O(-2b-2,18-2b+2j).
$$
At fixed total singleton and momentum size the noncontracting bundle degree stays nonnegative. For the first case $2p\ge f+k$, and in the second case the second degree counts the middle ends plus $k+j$. Multiplication by the products of the two triples of axis quadratics on $H^1$ implements the required contraction and multiplication. There is no $H^2$. The possible outgoing differential from $H^1$ to $H^0$ lowers $b$ by two, so cannot occur at $b\ge2$.

At least one product of axis quadratics is locally invertible. Pair its momentum combination with the column $22$ by the Koszul homotopy. The remaining two momentum strips act on the fixed $11,12$ and longer columns. Their width is at most $2+M\le11-h-q_c$ and their first two rows contain at most $4+2M$ boxes. These bounds concern the columns before adjoining the strips. The columns have at most $Q+k-q_c$ boxes, since they are unchanged from the tested position.

* Without currents at $h=0,1$, three rows before the two strips need $\mu_3+\mu_4+\mu_5=30,28$ boxes, exceeding $23,22$. At $h=2,3,4,5$ their width must reach $\mu_3\ge10,9,8,7$ respectively, exceeding $11-h$. At six and seven it would require $\lambda_3\ge5,6$ respectively, excluded by the [six- and seven-vector bounds](../spin-ten/upper/#six-vectors). At six the quadratic row cannot supply fifteen positive boxes.
* For one current the potential column has height one or three and there are three strips in all. On the quadratic row $\mu_4+\mu_5\ge20-2h$. The first two rows supply at most $4+2(9-h-q_c)+\min(2,q_c-1)\le19-2h$. At $h=5$ a higher vector row requires $\mu_4\ge8$, above the available width $10-h$.
* For one $D$ and one $C_4$, $h\le1$. The width before four strips is at most $7-h$, below $\mu_5=10,8$. At $q_c\ge8$ even $M\ge2$ is impossible.

## Two or three two-forms

For $s=2,3$ and $r=0$ one has $h\le3,1$ respectively. The estimate $b\ge2$ here holds on the open coefficient alone. Hence the preceding two-line calculation bounds the actual open cohomology by the linear types obtained from the fixed columns and at most two momentum strips. This bound can be used before adjoining any currents.

Use the [relative quotient through strict excess four](../spin-eleven/#strict-vector-arguments). Filter by cycle count before taking the gauge calculation and then by derivative degree of the open gauge coefficient. The currents retain their Lie derivatives. The strict bracket cohomology through degree four in this width has only the quadratic row, so every outgoing current step from a surviving degree is retained. Higher strict excess cannot contribute at $h\le3$ by the passive test. Positive linear degree can only contribute at $h=3,s=2$, requiring the rectangle. Before all four strips the width is at most $2+M+2\le6$, excluding this case.

Polarize and filter by derivative degrees on all but one current. Write $K_h^*$ for the strict quadratic row and $T_m$ for the current of spatial type $(m,1)$ with $m\ge1$. For the spatial type $\nu$ of all passive factors the weight needed in $K_h^*\otimes T_m$ is $\tau=(10-\nu_5,\ldots,10-\nu_1)$. With two currents the passive part has three strips and width at most $2+M+1\le8-h$ before them. With three it has four strips and width at most $2+M+2\le7-h$. Thus
$$
 \tau_1\le10,\qquad
 \begin{cases}
 \tau_2\ge2+h & (s=2),\\
 \tau_1\ge3+h & (s=3).
 \end{cases}
$$
Each type of $K_h^*$ has last entry at least $-h$, so horizontal interlacing gives $m\le10+h$. On the union of these two ranges the [one-label test](../../../odd/sextic/#the-quadratic-action) gives

| $h$ | Weights | Incoming | Middle | Outgoing |
|---:|---:|---:|---:|---:|
| 0 | 8 | 0 | 8 | 8 |
| 1 | 79 | 7 | 93 | 86 |
| 2 | 67 | 0 | 94 | 94 |
| 3 | 172 | 12 | 458 | 446 |

Each weight is exhausted separately modulo $1009$ and $1013$, hence in characteristic zero by the rational quadratic construction. Undo polarization by averaging. This finishes both corrections with the indicated transport filtration.

Run
~~~sh
python3 -IB ten-extra.py | cmp - ten-extra.log
python3 -IB ten-extra.py 1013 | cmp - ten-extra.log
~~~
