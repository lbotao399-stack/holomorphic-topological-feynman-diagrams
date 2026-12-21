# The twelve-gauge vertex and its next wheel

Here we determine the coefficient eliminated by the [two-probe argument](primitive.md#the-iterated-one-loop-term). Use the same first disk, $B_{0,2}$ first, with coefficient $1/86400$ on the polarized octic expression. Use $F$ for the [two-row invariant](../fourth.md#two-cartan-tests) defined with $B=\operatorname{Tr}_{\rm ad}/30$ on the chosen exceptional factor. Its contribution to the order-two vertex, with the semicolon separating the two symmetric rows, is
$$
 \boxed{-\frac1{72\,576\,000}\int B_{0,2}\,
            F(A,(dA)^5\,;\,A,(dA)^5).}
$$
In each row take the coefficient of the given volume form in the wedge of the five one-forms. This statement fixes the projection to the two-row generator in the [length-twelve decomposition](../fourth.md). It does not prescribe the other twelve-gauge coefficients.

## The marked hexagon at order two

For a gauge argument $Y$ let $L_Y=\operatorname{ad}Y$. For a gauge basis with vectors $(e_i)^a$, $1\le i\le248$, and kinetic matrix $B_{ij}$ use its inverse $B^{ij}$ to form
$$
        S(X,Y)=B^{ij}T_8(X^6,e_i,L_Y^6 e_j).
$$
Let $G$ be the $(6,6)$ projection of $S$. Alternating six pairs of slots gives
$$
 G(X,Y)=\frac17\sum_{\substack{0\le k\le6\\\mathrm{exchanged\ pairs}}}
      (-1)^k\binom6k S(X^{6-k},Y^k\,;\,X^k,Y^{6-k}).
$$
Indeed this picks the determinant-sixth-power character on the two letters. A tensor already in this character has the displayed mixed-row value $(-1)^k/\binom6k$ times its initial value by expanding the determinant. This explains the divisor seven.

Take the five ordinary cubics first and the marked disk last. In the pure thirteen-gauge contact at order two the only lower graph contributing to the one-bracket two-row sector is this wheel. The two internal letters on the disk are in incoming, outgoing order. In the [cyclic disk sum](../descent.md#the-ordered-disk-and-its-transgression) place the outgoing leg at the spectator by rotation. The ten choices agree including the cyclic sign. Moving that last leg through nine odd gauge letters contributes $-1$.

The incoming leg must hit an $A^2$ pair. Hitting a derivative instead leaves two whole external brackets. Collapsing them would give an invariant of length at most eleven, built only from metric and octic factors. These cannot enter the one-bracket two-row component by [the length-thirteen comparison](../fourth.md#one-bracket). The two choices of pair give the same term, with $[A,e_i]$ for the external-before-internal order. This gives $-20/86400$ before the graph factors.

The five adjoint actions along the path and the new action from $[A,e_i]$ may be symmetrized. Their commutators would supply another external bracket beside the surviving $A^2$. The five path momenta supply the heat determinant. Thus the tensor here is $S(A^2,(dA)^5\,;\,A,(dA)^5)$ in its indicated component. Taking the $G$ projection loses no two-row contribution. A symmetric twelfth trace and products or brackets of metric and octic factors stay in their own sectors upon insertion of $A^2$.

With the passive coefficient and the eight disk inputs first the Wick sign is $+1$. Equivalently the ordinary cyclic sign $-1$ is multiplied by the sign of moving nine odd external letters past five. Include the ordered heat $-1/5!$ and reflection divisor two. The coefficient is
$$
       -\frac{20}{86400}\left(-\frac1{120}\right)\frac12
                     =\frac1{1036800}.
$$
Subtract the common infinitesimal adjoint action from $Q_0$. On $A$ this leaves $A^2-[A,A]=-A^2$ and on $dA$ zero. The two rows have even coefficient parity, and the leading odd $B_{0,2}$ contributes another minus. Hence
$$
 Q_0\int B_{0,2}G(A,(dA)^5\,;\,A,(dA)^5)
      =2\int B_{0,2}G(A^2,(dA)^5\,;\,A,(dA)^5).
$$
This fixes the coefficient on $G$ to $-1/2073600$. The differential $\delta$ on a closed slot produces a separated metric or quartic and cannot change it. There is only one kinematic tensor in this component. A weight-nine total-derivative preimage in twelve gauge slots would require at least three bare letters in two symmetric rows. There is no incoming gauge differential from eleven slots in this sector either. Thus [unrestricted vanishing of $H^{12}$](unrestricted.md) also guarantees that the displayed differential cannot vanish on a nonzero two-row vertex.

## Converting the tensor to the measured colour units

On the Cartan let $\alpha,\beta$ be roots of norm squared two in Euclidean coordinates. In the [root convention](colour.md#root-evaluation), $[E_\beta,E_{-\beta}]=-H_\beta$ and $B(E_\beta,E_{-\beta})=-2$. For the octic polynomial $P_8(X)=\operatorname{Tr}_{\rm ad}L_X^8$, differentiating invariance gives
$$
 \beta(X)\,D^2P_8(X)[E_\beta,E_{-\beta}]
                =-DP_8(X)[H_\beta].
$$
Use $D^2P_8=56T_8(X^6,\cdot,\cdot)$, the root inverse metric $-1/2$ and the eight choices in $DP_8$. This gives
$$
 S(X,Y)=\frac1{14}\sum_{\substack{\alpha,\beta\\\mathrm{ordered\ roots}}}
    (\alpha,\beta)\frac{\alpha(X)^7}{\beta(X)}\,\beta(Y)^6 .
$$
Pair $\alpha$ with its reflection $\alpha-(\alpha,\beta)\beta$. The resulting numerator difference is divisible by $\beta(X)$. After division the only term surviving the six column alternations is $7(\alpha,\beta)\alpha(X)^6$. Every other term repeats $\beta$ on some pair. Including the average and the divisor seven,
$$
 G(X,Y)=\frac1{28}\sum_{\substack{\alpha,\beta\\\mathrm{ordered\ roots}}}
    (\alpha,\beta)^2
    \big(\alpha(X)\beta(Y)-\alpha(Y)\beta(X)\big)^6.
$$

For $F$ the corresponding weight is $n(\alpha,\beta)/4$ of [the Casimir calculation](../fourth.md#two-cartan-tests). The determinant vanishes at inner product $\pm2$. At inner product $0$ the numerator is 12 and at $\pm1$ its even part is $(32+2)/2=17$. Thus $F-35G$ on the Cartan is three times the unweighted determinant sum. The latter consists of polarizations of two sixth traces, hence products of metrics. In particular the [isolating derivative](../fourth.md#two-cartan-tests) gives
$$
       F_{YY}[H,H]=432000\,\mathrm i,\qquad
       G_{YY}[H,H]=\frac{86400}7\,\mathrm i .
$$
These are evaluated at the indicated isotropic Cartan pair. The test kills all the bracket and product generators and there is only one additional copy of $(6,6)$. This proves the claimed $F$ coefficient $-1/(35\cdot2073600)$.

## The iterated contribution

Use the [commuting-triple quotient and colour $W$](primitive.md#colour-after-imposing-the-brackets). In this quotient the insertion of $G$ in the next wheel satisfies
$$
             B^{ij}G(L_X^5 e_i,Y^5\,;\,e_j,Z^5)=W(X,Y,Z).
$$
To check this first take $S$ without projecting. Of the six actions in its second row replace one by the inserted adjoint action. For a position with $r$ powers of $L_Z$ on the left and $5-r$ on the right use the matrix $L_Z^r L_{e_j}L_Z^{5-r}$. Transposing the last actions through the kinetic form gives $(-1)^{5-r}$. With $f_{ijk}=B([e_i,e_j],e_k)$, the middle matrix has components $(L_{e_j})^i{}_k=B^{i\ell}f_{jk\ell}$. Reordering its two structure slots gives another minus, so the result is
$$
 (-1)^{6-r} f^{ijk} T_8(Y^5,L_X^5 e_i,L_Z^r e_j,L_Z^{5-r}e_k).
$$
Move the $5-r$ actions on the last leg to the middle one by invariance. Actions on $Y$ vanish and actions on the first leg would give six symmetric external slots. The remaining sign gives $-W(Y,X,Z)=W(X,Y,Z)$, independently of the position.

In the projection formula, two internal flags in the same original symmetric row give zero by skewness. For $k$ exchanged pairs the probabilities of keeping the two flags in place and interchanging them are $(6-k)^2/36$ and $k^2/36$. In the second case there is one more minus from skewness. The five-slot [determinant polarization](primitive.md#colour-after-imposing-the-brackets) then gives the multiplier
$$
 \frac17\sum_{\substack{0\le k\le6\\\mathrm{exchanged\ pairs}}}
 (-1)^k\binom6k
 \left(
  \frac{(6-k)^2}{36}\frac{(-1)^k}{\binom5k}
  -\frac{k^2}{36}\frac{(-1)^{k-1}}{\binom5{k-1}}
 \right)
 =\frac17\sum_{\substack{0\le k\le6\\\mathrm{exchanged\ pairs}}}
              \left(\frac{6-k}{6}+\frac{k}{6}\right)=1 ,
$$
omitting zero-probability terms before division.

On the two undifferentiated flags the order $(s,(dA)^5,t,(dA)^5)$ contributes a minus when the internal flags $s,t$ move to the right. The reversed placement has the same sign after reversing the skew path. The derivative replacements are already included in the [two kinematic probes](primitive.md#the-iterated-one-loop-term). Wick again gives plus. Hence the multiplier on that row is
$$
       -\frac1{2073600}\left(-\frac1{120}\right)
           \frac{-2}{2}=-\frac1{248832000}.
$$
Before multiplying by $W$, the independent contributions are
$$
 \begin{array}{c|rr}
       &\mathcal P&\mathcal Q\\ \hline
  \text{iterated wheel}&469/3&-7/24\\
  \text{four theta graphs}&35/3&7/24\\ \hline
  \text{sum}&168&0
 \end{array}
$$
The second sum is forced to vanish by [the unrestricted comparison](unrestricted.md) because its first input has momentum zero. The first reproduces the obstruction without eliminating the insertion coefficient.

[Replay](insertion.py) and [integer and rational results](insertion.log).
