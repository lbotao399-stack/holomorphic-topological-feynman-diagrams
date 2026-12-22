# The scalar spin trace on an ordered theta

Use the [second derivative coefficient](second-contact.md) on a formal pair at determinant order eight. We give a bound for the two-loop graph with two spinor arms, then apply it to the current and path representatives. The bound uses the sum over graph shapes, including transport insertions and arbitrary holomorphic derivatives on the skew arm.

## The two spinor arms

Orient the three arms from the ordinary trivalent vertex to the opposite one. Use the order $A,B,C$, with $A,C$ spinor and $B$ skew. The insertion can be at the opposite trivalent vertex, or bivalent on $B$. Require an undifferentiated spinor pair at the opposite endpoint acting by one skew matrix in the spin representation. The ordinary endpoint also acts by one skew matrix. For now regard both matrices as independent labels. They may be contracted with the skew arm after the calculation. At the ordinary vertex there is no external momentum.

In the sum over assignments of ordinary bivalent vertices, **the spin trace is a sum of symmetrized spin traces of at most six Lie words**. This holds before identifying the endpoint skew labels. The assertion uses the scalar part of the spin trace.

Here is the heat calculation. Fix the arm totals $R_P$ for $P=A,B,C$, and on each arm label the interior sites in decreasing order of the fraction $\sigma_j$ of its heat time after site $j$. Use the projective slice $R_A+R_B+R_C=1$. For momenta $p_j$ at the eight sites set
$$
 L=\sum_{j\ \mathrm{interior}}\sigma_j p_j,
 \qquad s_P=\frac{R_P^{-1}}{R_A^{-1}+R_B^{-1}+R_C^{-1}}.
$$
The [theta density](../../../../twoloop-universal/twoloop.py) has a common factor
$$
       \frac{R_A R_B R_C}{(R_A R_B+R_B R_C+R_C R_A)^7}
$$
times the determinant with columns
$$
   (L,0),\quad (0,L),\quad
   (R_A p_j,0),\quad(-R_B p_j,-R_B p_j),\quad (0,R_C p_j) .
$$
The last three alternatives refer to the arm of the site in question. Indeed the absolute simplex Jacobian on each arm supplies $R_P$ per site. For arm lengths $p,q,r$ the sign of the incidence and cycle determinant is $(-1)^{q-1}$, giving the minus on every middle-arm column. The Wick sign in the [open convention](../../../../type-i/exceptional/octic/primitive.md#the-two-loop-signs) is common. The [sign check](theta-contact.py) uses all 45 ordered compositions of eleven into three positive parts, without sorting the arms. A path with more than four sites has identically zero determinant because of the initial $L$ columns.

Use an odd auxiliary parameter for the even-length insertion. At a bivalent site its remaining block of eighteen external ghosts together with this parameter is odd, just as for an ordinary external ghost. At a trivalent mark the block stays at the endpoint. Thus reordering site labels into a fixed order cancels exactly the permutation sign on the corresponding determinant columns. For a common symmetry divisor, label the arms and the two endpoints first and divide by their permutation counts, retaining the mark and the colour assignment. This is the orbit formula for the ordinary graph symmetry factors. In particular there is no length-dependent factor left once the site orderings on each arm fill the cube of independent fractions. Zero determinants permit inclusion of all lengths.

Fix all labels and fractions on $B$. The values of $L$ and of every current on $B$ are independent of the distribution of the other sites between $A,C$. In fact the current entering site $i$ on $P$ is
$$
        s_P L+
        \sum_{j\ \mathrm{on}\ P}
          (\mathbf1_{\sigma_j>\sigma_i}-\sigma_j)p_j .          \tag{1}
$$
The current jumps by $p_i$ there. Its weighted mean on $P$ is $s_P L$, so the voltage drops agree. The three initial currents sum to zero. This proves (1), with no assumption on the momentum at the marked endpoint. A scalar transport on a spin arm pairs (1) with its vector polarization, up to the common sign of the transport action.

Expand every such pairing by choosing the $L$ term or one site $j$ on that arm. In the latter case draw an arrow $i\to j$. The connected sets must each go on a common spin arm. A connected set containing a gauge action contains exactly one such action and no $L$ choice, since only transport sites have outgoing arrows and they have at most one. Indeed a connected set of size $k$ needs at least $k-1$ arrows. A set containing no gauge action can be summed separately. In a set with a gauge action the whole scalar coefficient apart from the determinant columns is independent of the choice of spin arm, by (1).

Compute the determinant by exterior multiplication in the direct sum of two momentum spaces. Attach to each interior column a distinct odd bookkeeping letter, making the labelled columns even and square-zero. At the end take the coefficient of all eight letters in their prescribed order. For a connected set with a gauge action let $z_j^P$ be the product of all its labelled columns on $P$, times its scalar transport coefficients. Let $U_P$ be the ordered product of $1+z_j^P A_j$ for the gauge matrices $A_j$ in their path order, with the last action on the left. Equivalently each factor is its exponential. At this stage the products are in the enveloping algebra over the even coefficients. In the spin representation the summed trace, after extracting the labelled coefficient, is
$$
             \operatorname{Tr}_S(M\,U_A\,N\,U_C^{-1}).
$$
Here $M,N$ are the endpoint actions. Transposition on the second arm reverses its order and negates skew actions, giving the inverse. The scalar transports are transposed as scalars in colour. Their current signs have already been taken in the common orientation in (1). The labelled coefficient forces each connected set to be used on exactly one arm.

Quotient the exterior algebra by the ideal generated by the five-dimensional space
$$
                     \{(R_A v,-R_C v): v\in\mathbb C^5\}.
$$
Then each $z_j^A=z_j^C$ and $U_A=U_C$. The Lie series $\log(U_A U_C^{-1})$ consequently has all coefficients in this ideal. The two initial columns already span $(R_A L,-R_C L)$, or give zero if $L=0$. Thus any product of five of these logarithms vanishes after the initial columns are included. In
$$
            M\,(U_A N U_A^{-1})\,\exp\log(U_A U_C^{-1})
$$
the middle factor is one Lie element by conjugation and the exponential contributes at most four. Symmetrizing into Lie words cannot increase this count. This proves the bound. In the scalar spin trace only even symmetric degrees occur, by skew transposition. At degree six the only term with three nonempty vector traces is the product of three metric pairs.

## The projected order-eight representatives

Use the [full Clifford lift](spin-lift.md) and its [current and exterior path representatives](spin-five-current.md). In addition use the removals with [six two-forms](marked-three/) and [two fourth traces](marked-four-form.md). Below $s,r$ count copies of the two-form $D$ and the fourth trace $C_4$. The pure coefficient $P$ has at least one fourth trace in each monomial. The spinor coefficient includes its metric completion $Z_D$. Other spinor terms have $b$ exterior triples and $c$ exterior quintuples with undifferentiated spinors. A path of either length is a single skew matrix, completely symmetric in the colours of its first jets. Let $h$ count vectors at the mark.

Through seven output vectors, the ten-factor projection of $T_2^{[0]}$ is zero. Its nine-factor projection can use only the following two terms, with all five copies of $D$ uncut:
$$
\begin{array}{c|ccc|l}
\text{mark}&h&s&r&\text{cut}\\ \hline
 P&6&5&1&\text{two skew flags on the same fourth trace}\\
 Z-Z_D&5&5&0&\text{two spinors and one skew flag on the triple}.
\end{array}
$$
In each case the spin trace must have symmetric degree six, its endpoints in one metric pair, the remaining four Lie words in two other pairs.

For the tree, a bulk substitution preserves a whole fourth trace. In the open bracket the second-order wall vertex is made of metric pairings of Lie words, by its length seven. Its skew gradient is a Lie word times metric spectators, by invariance of the pairing. Applying that gradient to one slot of a fourth trace leaves a cyclic Lie-degree-four factor. In the one-loop case the [open forest](second-contact.md#which-graphs-can-consume-spinors) meets the insertion independently on each gauge flag. Each incoming colour is a Lie word by the ordinary cubic and scalar transport vertices. Thus this contact again retains the fourth trace.

In the two-loop graph the vector count cannot decrease. For $P$ the [count](theta-contact.log) from $h+2s+4r=20$ gives $s+r\le6$ after the removals. With all edges skew the number of traces increases by at most two. Indeed each arm carries a string of commutators, with its letters distributed on the two index lines. The cut traces give at most one segment per cut, and joining these by the ordinary cubic gives at most as many new circles as cuts. With at most three cuts the increase is at most two. With spin edges a pure mark must be bivalent on the skew arm. Two distinct cut traces leave at most four spectators, and inserting their remaining segments at the two spin endpoints cannot increase the spin trace count of three. For a single trace cut twice, contracting the skew endpoint pair through this trace can split one existing cycle in two at most. To reach nine requires five spectators, hence the first displayed mark, and all three spin cycles with both endpoints in the same cycle. These endpoints must therefore form one of the metric pairs.

For $Z_D$ the surviving fourth trace must be cut by a third flag at the mark. This leaves at most four two-form spectators. The spinor bilinear of the metric current has no Clifford ends. Even with differentiated spinors, the ordinary endpoint and the other actions supply at most nine skew matrices on the spin cycle. The ordinary endpoint receives the remaining third-flag segment through skew commutators. Thus at most four additional cycles result.

For the remaining marks put $n=b+c$. The [enumeration](theta-contact.py) uses
$$
       2+h+2s+4r+3b+5c=20,\qquad n\text{ odd},\qquad c\le1 .
$$
It also uses the [width bound](spin-reduction.md#the-two-filtrations), the [three-path removals](spin-five-current.md#the-possible-two-spinor-marks) and the single-path removals above. It leaves only $n=1,3$. A bivalent spinor mark retains every fourth trace. When it has no such trace, each uncut path is one matrix in the scalar Clifford contraction. After closing the two ordinary skew endpoint labels, the $n$ matrices and at most seven other actions can give at most $\lfloor(n+7)/2\rfloor$ nonempty cycles, since a single skew matrix has zero trace. A single path paired with just one matrix gives a symmetric fourth or sixth trace, killed by projection. Thus even the equality case $n=1,s=5$ cannot contribute here.

For a trivalent spinor mark with $n=3$ there are at most two two-form spectators. A skew flag on a current leaves at most one additional matrix, the remaining segment of that current. The eight ordinary sites supply at most eight actions, including those on the skew arm. The total is at most $2+\lfloor(3+1+8)/2\rfloor=8$. Cutting a triple instead gives at most $2+\lfloor(2+2+8)/2\rfloor=8$. For a cut quintuple without an intact fourth trace there is at most one two-form, giving $1+\lfloor(2+4+8)/2\rfloor=8$.

Finally $n=1$ has at most five two-forms. If the skew flag hits a current, insert its remaining segment into the ordinary endpoint through the skew arm. The marked endpoint is a single path. This gives at most three further traces by the spin bound. If the flag hits the path itself, the two endpoints are contracted through the skew arm and the derivative of the path. This can split one trace, as for the double cut of a fourth trace. The only way to reach nine again requires five spectators and a metric pair of endpoints. This gives the second displayed mark.

This is a bound on $T_2^{[0]}$ for the reduced representatives themselves. The [joint equation](../ten.md#what-the-next-wall-equation-must-control) also contains $T H_9$, and changing the order-eight representative changes the order-nine insertion.

Run `python3 -IB theta-contact.py | cmp - theta-contact.log` here.
