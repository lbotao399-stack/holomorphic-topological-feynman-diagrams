# The four-loop equation through nine field strengths

Use the [fifth-order solution](fifth.md) of the minimal twist on $\mathbb R\times\mathbb C^5$, with a simultaneous choice of its last two coefficients as below. Write $g$ for the cubic coupling, $u=\hbar^2$ for the square of the loop parameter and $\lambda$ for the curvature coupling with $\lambda^3=gu/(14\,155\,776\pi^{10})$. For the local action
$$
             I+\lambda J+\lambda^2K-uB-\lambda uC+\lambda^2 u I_5+u^2 I_6
$$
the coefficient of $u^2$ in the quantum master equation is $Q_g I_6+R_6$, with $Q_g=\{I,-\}$ the classical differential. For the unrooted contacts $\mathcal O_l$ at loop number $l$ and primes denoting derivatives in the interaction,
$$
\begin{aligned}
 R_6={}&\mathcal O_4(I)-\mathcal O'_2(I)B+\tfrac12\{B,B\}\\
 &+\frac{g}{14\,155\,776\pi^{10}}\left(
  \mathcal O''_2(I)(J,K)+\tfrac16\mathcal O'''_2(I)(J,J,J)
                         +\{J,I_5\}-\{K,C\}\right).
\end{aligned}                                                     \tag{1}
$$
On the strict fields the vector $X$ is divergence-free and the potential $\gamma$ enters by $F=\partial\gamma$, a closed two-form. Denote the component with $w$ field strengths by a subscript $w$. At $g=1$ let $d_0$ be vector transport and $d_2$ the replacement $X\mapsto(F\wedge F)^\sharp/2$ using the volume. There exist simultaneous polynomial components on arbitrary jets satisfying
$$
 \begin{aligned}
 d_0(I_6)_1&=-(R_6)_1, &
 d_0(I_6)_3&=-(R_6)_3-d_2(I_6)_1,\\
 d_0(I_6)_5&=-(R_6)_5-d_2(I_6)_3, &
 d_0(I_6)_7&=-(R_6)_7-d_2(I_6)_5,\\
 d_0(I_6)_9&=-(R_6)_9-d_2(I_6)_7 .
 \end{aligned}                                                     \tag{2}
$$
No rank condition on $F$ or its derivatives is imposed. This is a result on the sum in (1). The separate four-loop integral has not been evaluated here.

## The contact and its closure

The interior contact has $5l+2$ vertices and $6l+1$ edges. For $l=4$ all vertices are classical. For $l=2$ the three possible insertions use one $-B$, the pair $J,K$, or three copies of $J$. The latter two use one power of $\lambda^3/u$ after extracting $u^2$. The unordered triple gives $1/3!$. At tree level the unordered double insertion of $-B$ gives $1/2$ and the two different mixed pairs give opposite signs. These are all terms by the [coefficient calculation](fifth.py).

Let $R(S)$ be the full local defect for interaction $S$. With the fifth-order action the first possible defect has degree twelve in the integer grading $\deg\lambda=2,\ \deg\hbar=3$. The [interior identity](scales.md) $R'_S R(S)=0$ at that degree is $Q_gR_6=0$. In particular the contribution of the four-loop graph family is included even when the two-loop insertion itself has nonzero differential.

The [strict reduction](fifth.md#density-and-potential) applies to all seven terms. In a loop, a scalar-potential vertex either is univalent or transfers its divergence to an exact shift of an adjacent potential. The shift annihilates every remaining variation. The remaining density legs are external and the second variation of the classical three-potential term leaves a field strength. Each undifferentiated classical vector insertion vanishes by the [heat composition test](wall/heat.md#relative-tests-in-the-wall-operation). Brackets of the corrections preserve these conditions on their external legs. Hence the projection to the strict fields is the sum of the strict contacts with the same coefficients.

## Matching the two higher primitives

Use the [auxiliary parameter](wall/branch.md) at unit coupling. At power $m$, determinant order $n$, vector count $h$ and form count $w$,
$$
 h+w=m+3\ \text{on inputs},\qquad h+w=m+4\ \text{on defects},
 \qquad 2n=m+w-1 .
$$
Keep $m\le12$ and $n\le10$ simultaneously. The omitted terms form an ideal for the polarized operations since trees add both indices and each loop adds three and one, respectively. At $n=9$ the retained defects have
$$
 \begin{array}{c|rrrrr}
 m&8&9&10&11&12\\
 h&1&3&5&7&9\\
 w&11&10&9&8&7
 \end{array}
$$
At $n=10$ they have
$$
 \begin{array}{c|rrrr}
 m&9&10&11&12\\
 h&1&3&5&7\\
 w&12&11&10&9
 \end{array}
$$
The [joint solution through eight](wall/full-eight.md) removes both lower defects. Recompute the ninth bulk and wall terms. The [tenth-order argument](wall/ten.md#reduction-to-the-eighth-wall-equation) solves the ninth bulk equation in full, cancels the free two-form part of the ninth wall class by a closed bulk change and lifts the two internal colour blocks together. Its [two projections](wall/paths/spin-nine/contact.md) include the oriented hexagon with an internal half-spinor. The resulting bulk solution supplies both displayed rows of form counts with the same lower coefficients.

Use the [bulk generator flows](wall/branch.md#changing-the-representative) after the wall comparison. Since $n\le m+1$ on inputs, the coefficients through $m=8$ are complete. Match $\lambda J,\lambda^2K,-uB$ and remove powers one, three and five by the [first six comparisons](wall/branch.md#the-first-six-powers). An even coefficient through twelve cannot involve two of the remaining odd powers, whose sum would be at least fourteen. Interior contacts have even loop number. Thus the odd powers do not enter (2).

Write $A'$ for the strict integrated cochains with positive vector jets and $B'$ for the subcomplex satisfying the ten constant two-form actions. The [translation theorem](../curvature-coupling/third-order/constant-forms/tower/translation.md) gives the two isomorphisms
$$
 H^{11}(B')_{35}\longrightarrow H^{11}(A')_{35},\qquad
 H^{13}(B')_{45}\longrightarrow H^{13}(A')_{45}.
$$
First use the [power-eight comparison](fifth.md#one-choice-of-the-lower-coefficients). Correct the previous Ward primitive by a Ward representative of the difference class and match the resulting $-\lambda u C$ by a generator at power eight. Retain its changes at **both** powers ten and twelve.

At power ten the retained components of $I_5$ have $w\le11$ after division by the scalar coefficient of $\lambda^2 u$. Complete them at $w=13$ by the [fifth-order extension](fifth.md#the-seven-form-counts). The resulting primitive of $-R_5$ and a Ward primitive of this same $-R_5$ differ by a closed thirteen-input term. Use the second isomorphism to add a Ward representative of its class to the Ward primitive. Match the resulting $I_5$ by a power-ten generator, including the induced change at twelve. Only the projection of this change to $n\le10$ is needed. Neither matching assumes uniqueness. Lift the resulting $C,I_5$ in that order by the [density recursion](fifth.md#density-and-potential). This gives one full lower solution for (1).

Finally divide the power-twelve coefficient by the scalar coefficient of $u^2$ in that power. The retained $w$ are precisely $1,3,5,7,9$. The bulk equation becomes (2). The [filtered translation comparison](wall/branch.md#translation-comparison-at-fixed-count) also gives the simultaneous ordinary polynomial equations.

## The remaining independent test

The interaction has fifteen inputs. The derivative count includes extraction of $F$ from $\gamma$. The coupling exponents in the table are fixed by (1) and the extra $g$ in the quadratic substitution.
$$
 \begin{array}{c|rrrr|rr|rr}
 w&1&3&5&7&9&11&13&15\\
 h\text{ in }I_6&14&12&10&8&6&4&2&0\\
 h\text{ in }R_6&15&13&11&9&7&5&3&1\\
 n&6&7&8&9&10&11&12&13\\
 5n+h-w\text{ in }I_6&43&44&45&46&47&48&49&50\\
 \text{power of }g&2&3&4&5&6&7&8&9
 \end{array}
$$
The first open equation is
$$
             d_0(I_6)_{11}=-(R_6)_{11}-d_2(I_6)_9 .
$$
Its right side has five vector slots and ordinary vector degree ten. If it holds for this choice of the preceding components, the last two right sides are successively closed with ordinary vector degrees eight and six at principal weight $45=5\cdot9$. The [extension theorem](wall/extension.md) applies since $13\le9+6$ and $13-9$ is even. No vector remains at fifteen forms. The full sixth-order conclusion also requires the simultaneous Ward step at integrated degree sixteen and weight 55, regular coupling and the full density lift.

Run the [grading replay](sixth.py) with
~~~sh
python3 -IB sixth.py | cmp - sixth.log
~~~
It checks every possible profile in the double truncation, the surviving insertions and the two tail degrees. The polynomial existence argument uses the linked cohomology calculations.
