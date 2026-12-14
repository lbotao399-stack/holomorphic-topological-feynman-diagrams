# Several dipoles on the same graph

## The determinant identity

Use the [original orientation](README.md#current-and-orientation-conventions)
and let $K[W]$ denote the purely holomorphic integral with weight $W$.
Let $n$ be the positive loop number and $H$ the holomorphic dimension.
On a connected admissible graph suppose that $k$ source directions
are unit dipoles on distinct ordered original edges $S$. A dipole gives
$+1$ at the tail and $-1$ at the head. The other directions are free.
One may take the dipoles after an invertible constant source basis
change. Its determinant to power $n$ multiplies both sides of each
integral identity, so all integrals below retain the original sign.

Write $Y$ for the current matrix of the dipoles, with rows on all edges
and columns ordered by $S$. Let $M$ be the square restriction to rows
$S$. Multiply conductances on $S$ by $c_i=1+s_i>0$, write
$D=\operatorname{diag}(s_i)$ and put
$\Delta=\det(I+D M)$. For a product $W$ of $r$ maximal minors of $Y$
using all $k$ columns and arbitrary ordered row sets, let $m_i$ be
the number of those minors using the row of edge $i$ in $S$. Then

$$
 K[W\Delta^{-(n+H+r)}]
 =\left(\prod_{i\in S}c_i^{-H-m_i}\right)K[W].
 \tag{1}
$$

In particular there is no division by a signed bare period.

**Proof.** Let $B$ be the grounded edge by vertex incidence matrix
with positive tail convention and $G$ the diagonal matrix of
conductances. Subscripts $S$ restrict edges. For the grounded
Laplacian $L=B^tGB$ one has $Y=GBL^{-1}B_S^t$.
Denote new quantities by primes and let $C$ scale all edge rows
by the factors above, using one off $S$. Then

$$
 L'=L+B_S^t D G_S B_S,\qquad
 \frac{\det L'}{\det L}=\Delta>0,\qquad
 Y'=C Y (I+D M)^{-1}.
$$

The determinant follows by exchanging rectangular factors.
The current formula follows by multiplying $L'$ into $L^{-1}B_S^t$.
In particular each maximal minor acquires the product of its row
factors divided by $\Delta$. Now apply the
[single conductance Jacobian](../six-loop-source-polynomials/dipole.md#rescaling-a-single-conductance)
successively. Each step multiplies the signed volume by $c_i^H$
divided by the *successive* Laplacian determinant ratio to power
$n+H$. Those ratios telescope to $\Delta$. The change of positive
projective lengths is orientation preserving, giving (1).

## Two dipoles

Write $s_1=x$, $s_2=y$ and

$$
 M=\begin{pmatrix}a&l\\r&b\end{pmatrix},
 \qquad \Delta=(1+xa)(1+yb)-xy lr .
$$

The inverse above gives $l'=c_1l/\Delta$ and $r'=c_2r/\Delta$.
For nonnegative integers $i,j,d$ put
$W=l^i r^j(\det M)^d$, $p=n+H+i+j+d$, $u=H+i+d$ and $v=H+j+d$.
Thus $K[W\Delta^{-p}]=c_1^{-u}c_2^{-v}K[W]$. With
$(t)_m=\prod_{h=0}^{m-1}(t+h)$, including $(t)_0=1$, this gives

$$
 K\!\left[W\sum_{h=0}^{\min(m,k)}
 \binom{m}{h}\binom{k}{h}\frac{h!}{(p)_h}
 a^{m-h} b^{k-h}(lr)^h\right]
 =\frac{(u)_m(v)_k}{(p)_m(p)_k}K[W]
 \qquad(m,k\ge0).
 \tag{2}
$$

Here $k$ counts powers of $y$. Expand first in $xy lr$.
Its $h$th power carries the factor
$(p)_h(1+xa)^{-p-h}(1+yb)^{-p-h}/h!$.
Take the coefficient of $x^m y^k$ and cancel
$(-1)^{m+k}(p)_m(p)_k/(m!k!)$. The spanning tree current formula
bounds all entries uniformly, so these series converge absolutely
and uniformly on a small closed bidisk. The graph measure has
finite total variation.

In the [five-loop census](../fiveloop/enum_d3.json), 22 graphs have
both edges $8\to9$ and $10\to11$. Take the first unit source column
minus the second, then the third unit column. Complete this pair by
the second unit column, a basis change of determinant $-1$.
For every such graph,

$$
 K[ab+lr/8]=\frac{9}{64}K[1],\qquad
 K[l(ab+lr/9)]=\frac{4}{27}K[l].
$$

In particular [graph 307](direct_307.json) gives (2) at every
bidegree for $W=l$ with

$$
 K[l]=-\frac{12860117033}{427760403840000}
 -\frac{630999143}{15842977920000}\zeta(3)
 -\frac{113}{17463600}\zeta(3)^2
 +\frac{74093}{880165440}\zeta(5).
$$

On [graph 358](wagner/current_358.json) both $K[l]$ and $K[r]$
vanish. More generally the vertex permutation
$(0\,6)(1\,7)(3\,5)(10\,11)$ preserves the graph, fixes the
first dipole and reverses the second. It preserves the signed
measure. Indeed the edge permutation and the induced changes
of chord and source bases give a constant sign, necessarily
positive by the [nonzero bare integral](wagner/358.json).
Both cross currents change sign, so every individual moment
with $i+j$ odd vanishes, even with arbitrary powers of $a,b$
and the determinant. In general (2) determines weighted sums.
The two direct currents need not be independent. The
[independent inversion](../../../notes/reviews/2026-12-13-dipole-determinant.md)
recovers individual moments from the pure cross moments.

## All four individual powers on graph zero

For [series and parallel reduction](../../../code/htk/spred.py)
with the generic plan, let $X_1,\ldots,X_5$ be the coordinates
named respectively
`x1_2_2`, `x2_1_2`, `x3_1_2`, `x4_1_2`, `x4_3_2`.
Let $W_1,\ldots,W_5$ be `w1_2`, `w2_2`, `w3_2`, `w4_2`, `w4_3`
and set

$$
 (V_1,\ldots,V_6)
 =(W_1,1-W_2,1-W_3,1-W_4-W_5,W_5,W_4).
$$

On edges 14 and 15 the reduced currents satisfy the following
identities. Put $A_5=1$ and, descending from $t=4$ to $1$,
$A_t=1-X_t+V_t X_t A_{t+1}$. Then

$$
 a=A_1,\quad b=1-X_5+V_5X_5,\quad
 l=V_1V_2V_3V_4 X_5,\quad r=X_1X_2X_3X_4 V_5 .
$$

The original reduced signed density relative to simplex measure is

$$
 -(1-V_1)^2 V_2(1-V_2)^2 V_3^2(1-V_3)^2
 V_6^2V_4^3 X_1^4X_2^3 X_3^2 X_4 X_5^4 .
$$

The [verifier](simultaneous.py) compares all five identities
coefficientwise. The unused triangular coordinate at each $X_t$
integrates to $1-X_t$. Hence the total is $K[1]=-1/587865600000$.
After division the nine independent blocks are

* $X_t$ with beta parameters $(6-t,2)$ for $1\le t\le4$ and
  $X_5$ with $(5,2)$,
* $V_t$ with beta parameters $(t,3)$ for $1\le t\le3$,
* $(V_4,V_5,V_6)$ with Dirichlet parameters $(4,1,3)$ on their
  sum-one triangle.

Here each parameter gives the power of its share plus one,
using the complementary share as the second beta variable.
Expanding the four recurrences and $b$ by the binomial theorem,
and integrating each block, gives the complete individual answer

$$
\begin{aligned}
 \frac{K[a^m b^k l^i r^j]}{K[1]}
 &=
 \sum_{\substack{m=h_0\ge h_1\ge h_2\ge h_3\ge h_4\ge0\\0\le g\le k}}
 \left(\prod_{t=1}^{4}
 \binom{h_{t-1}}{h_t}
 \frac{(6-t)_{h_t+j}(2)_{h_{t-1}-h_t}}
 {(8-t)_{h_{t-1}+j}}\right)
 \binom{k}{g}\frac{(5)_{g+i}(2)_{k-g}}{(7)_{k+i}}
 \\
 &\qquad{}\times
 \left(\prod_{t=1}^{3}\frac{(t)_{i+h_t}}{(t+3)_{i+h_t}}\right)
 \frac{(4)_{i+h_4}(1)_{j+g}}{(8)_{i+j+h_4+g}} .
\end{aligned}
$$

For example $K[ab]/K[1]=62/441$ and $K[lr]/K[1]=1/3528$.
The normalized covariance of $a,b$ is $-1/28224$, exactly
the correction required by (2).

## Reproduction

Run in this directory to reproduce the [exact receipt](simultaneous.json).

~~~sh
python3 -B simultaneous.py | cmp - simultaneous.json
~~~

The 44 rational charts check the full grounded current and signed
volume transformations on the 22 graphs at $(c_1,c_2)=(3/2,4/7)$.
The graph zero calculation checks 11 integrals directly against the
simplex engine and tests (2) through bidegree $(6,6)$ for seven choices
of $(i,j,d)$, including a cubic determinant. This gives mixed insertions
on existing graphs and makes no change to the graph counts.
