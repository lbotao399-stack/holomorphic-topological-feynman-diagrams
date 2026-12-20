# Exchanging two highest-root lines

Keep the [coprime fusion labels](fusion.md) with $N,M\ge2$, $t=N/(N+M)$. The charge on the line is $p\theta$ for $p=-c'$ and $\theta=e_1-e_N$. Its ground weight is
$$
 h_\theta=t-(N-1)(1-t)=Nt-N+1.
$$
The two identical incoming lines occupy zero and one. Use the counterclockwise half turn [fixed by translation and analytic continuation](channels.md#exchange). For each row the common phase is $\exp(\pi\mathrm i(h_\nu-2h_\theta))$. In a two-copy row multiply that phase by the exchange of the two ordered periods.

| Output $\nu$ | Condition | Copies | $h_\nu-2h_\theta$ |
|---|---|---:|---:|
| $0$ | always | 1 | $-2h_\theta$ |
| $\theta$ | $\min(N,M)=2$ | 1 | $-h_\theta$ |
| $\theta$ | $N,M\ge3$ | 2 | $-h_\theta$ |
| $2\theta$ | $M\ge4$ | 1 | $2t$ |
| $2e_1-e_{N-1}-e_N$ and $e_1+e_2-2e_N$ | $N,M\ge3$ | 1 each | $1$ |
| $e_1+e_2-e_{N-1}-e_N$ | $N\ge4$ | 1 | $2(1-t)$ |

Apply the [two unit steps](fusion.md#a-segment-on-every-adjacent-pair) to the sheet list $(1,0,\ldots,0,-1)$. The two changed sheets in a nonzero step determine the channel. Keeping dominance and spread at most $M$ gives the table. Substitution into $h_\nu=t\|\nu\|^2/2-(1-t)\langle\rho,\nu\rangle$ gives the powers. The [root-step amplitudes](valleys.md#every-nonzero-root-step) have nonzero top, including the step to the vacuum by permutation, so the half turn there is fixed by that power alone.

## Ground integral on the diagonal

For $N=2$ the single period is $\mathrm B(1-2t,1-2t)$, Euler's beta integral, nonzero since $M\ge3$. Take $N\ge3$. The finite Dynkin labels of $\theta$ are one at both ends and zero elsewhere. The [diagonal chambers](valleys.md#chambers) used in the [simple quotient](walls.md) are precisely the increasing and decreasing orders. Use $n=N-1$ screenings. In the increasing order hold $u_1=u,u_n=v$ fixed with $0<u<v<1$. The intervening gaps are positive with sum $v-u$. Integrating them gives
$$
 (v-u)^{(n-1)(1-t)-1}
 \frac{\Gamma(1-t)^{n-1}}{\Gamma((n-1)(1-t))}.
$$
The remaining density multiplies this by $[u(1-u)v(1-v)]^{-t}$. Reflection $u_i\mapsto1-u_i$ interchanges the orders, keeping the positive real loads. Hence both top amplitudes equal
$$
 F=\frac{\Gamma(1-t)^{N-2}}{2\Gamma((N-2)(1-t))}
 \ S_2\!\left(1-t,1-t,\frac{(N-2)(1-t)-1}{2}\right).
$$
Here $S_2$ is the [square Selberg integral](channels.md#the-integrals). Its third argument exceeds $-1/2$ and $-(1-t)$ since $N(1-t)>1$. In particular $F>0$ also at $M=2$, where the two periods are the same simple block by the one-dimensional bound.

## First transmitted level

The transmitted current at level one tests
$$
 p\left(\theta-\sum_{\substack{1\le i<N\\\mathrm{screenings}}}u_i\alpha_i\right)
$$
in the brane metric. A half turn multiplies this level by minus the ground phase and adds the translated top. Indeed $L_{-1}$ on the transmitted top inserts $(p/\kappa)J_{\theta,-1}$ by the [improved stress tensor](screening.md). The first positive current contracts with it to give $p\theta$. After stripping the phase the resulting vector is
$$
 p\sum_{\substack{1\le i<N\\\mathrm{screenings}}}u_i\alpha_i
 =p\left(\theta-\sum_{\substack{1\le i<N\\\mathrm{screenings}}}
                      (1-u_i)\alpha_i\right).
$$
Apply the linear [Miura top tests](valleys.md#testing-with-the-miura-modes) to this equality. They are evaluated on the projected matrix elements, with no assumption that a bare current descends. The reflected load is that of the opposite order. These tests determine the full block by [the wall calculation](walls.md#the-affine-relation-and-the-full-rank-of-the-outgoing-tests). Consequently for $N,M\ge3$ the exact matrix is
$$
 \boxed{\exp(-\pi\mathrm i h_\theta)
 \begin{pmatrix}0&1\\1&0\end{pmatrix}.}
$$
The antisymmetric combination has vanishing ground amplitude. For $\min(N,M)=2$ only the positive sign occurs.

## First appearance of each sector

For a dominant neutral output $\mu$, let $P$ be the partition of its positive sheet entries and $Q$ the partition of the absolute values of the negative entries in reverse sheet order. Their common size is
$$
 D=\sum_{\substack{j:\,\mu^j>0\\\mathrm{positive\ sheets}}}\mu^j
   =\max_{0\le i\le N} r_i,
$$
where $r_i$ are the [integer segment numbers](segments.md). The total numbers of rows and of columns of the two diagrams are bounded by $N$ and $M$ respectively.

Starting in the vacuum, the **minimum** number of highest-root insertions giving this output is $D$. Every insertion increases the positive sum by at most one. Equality at every step requires increasing one nonnegative sheet and decreasing a different nonpositive sheet. Conversely grow one box of $P$ and one box of $Q$ at each step, preserving partition order. The positive and negative rows stay disjoint. The spread even at the intermediate single step never exceeds its final value. All such changes are allowed root steps with multiplicity one. In particular the multiplicity at first appearance is
$$
 f^P f^Q ,
$$
where $f^P$ counts standard Young tableaux, fillings by $1,\ldots,D$ increasing in rows and columns. Each filling records the step adding every box. The same construction gives an actual tree of nonzero [screened three-point blocks](bound.md), since every outward step here is positive. Thus the single highest-root object generates the entire simple line category under fusion and taking summands.

The weight is obtained by adding the two boxes at each step. With $(i,j)$ the row and column of a box, starting at one,
$$
 h_\mu=D h_\theta+
 \sum_{\substack{(i,j)\in P\sqcup Q\\\mathrm{boxes}}}
       \big(t(j-1)+(1-t)(i-1)\big).
$$
Indeed a row of length $l$ contributes $l^2/2=l/2+\sum_{\substack{1\le j\le l\\\mathrm{row\ boxes}}}(j-1)$ to half the square and $l((N-1)/2-(i-1))$ to the Weyl pairing.

Exchanging stacks transposes **both** diagrams. To check the sign use the residues $m_i=N-i+\mu^i$ modulo $N+M$. For the exchanged weight $\mu'$ put $m'_j=M-j+\mu'^j$. The [complement identity](fusion.md#identification-and-the-sheet-polynomial), after cancelling the invertible factor $N$ modulo $N+M$, says that the lists $m_i$ and $-1-m'_j$ partition all residues. For two empty shapes this is immediate. Adding box $(i,j)$ on the positive side and $(j,i)$ on its transpose exchanges the adjacent residues $N-i+j-1,N-i+j$. On the negative side the same operation exchanges $i-j,i-j-1$. This proves the complement identity at the proposed partner. Uniqueness follows from the [unique lifts](fusion.md#integer-fusion-algorithm). Transposition interchanges the two coefficients in the weight formula, preserving the weight and the first multiplicity.

[Exact exchange and path tests](exchange.py) run with `python3 -IB exchange.py | cmp - exchange.log`.
