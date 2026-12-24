# The ninth projection of the tenth pair

Use the [formal pair](../../eleven-nine.md#a-common-two-spinor-lift) in total degree twenty-four. Write $J_0,J_2$ for its pure and two-spinor terms. On pure output let $T^{[0]}$ be the first contact, $B=T^{[0]}(0,-)$ its spinor part, and $\pi_9$ the projection to nine cyclic factors all of Lie degree two. Fix the pure metric components down to seven factors. Then the remaining homogeneous freedom satisfies
$$
                  \pi_9 T^{[0]}(J_0,J_2)=0\pmod{\operatorname{im}d}
                       \qquad(h\le9).
$$
Here $h$ counts vectors. For a difference of lifts use $dJ_0=0$ through eleven, $d_S J_2+\beta J_0=0$ modulo $f\ge7$ through nine, and zero metric classes of $J_0$ at seven factors and above. We give also the version with one specified source for the triple. For that version the conclusion is an identity modulo boundaries, without assuming the individual contact closed.

## Pure input

Use the [pure reduction](ten-pure.md#the-coupled-cut) at eight or more cycles. This also allows the inhomogeneous source there to be a sum of current terms with a fourth trace, supported at five and seven vectors as in that calculation. Remove the prescribed zero metric classes by the full pair differential, including its spinor bracket. Use the metric completion on those current representatives and subtract $J_0^{(1)}$ from $J_2$. Write $D,C_4$ for the metric current and the fourth trace, $s,r$ for their counts.

Every term at seven cycles which is left after removing $\pi_7 J_0$ contains a cyclic factor of Lie degree at least four. It need not be a current representative. A tree keeps this factor. A skew loop adds at most one cycle. At fewer than seven cycles even a tree cannot reach nine. At eight or more cycles, after the scalar and two-vector reductions, two cuts on different traces give at most eight cycles since
$$
            h+2s+4r=24,\qquad h>0,\quad r\ge1,\quad (h,r)\ne(2,1)
                   \quad\Longrightarrow\quad s+r-1\le8.
$$
Thus the only cuts to consider are two on the same fourth trace at
$$
                (h,s,r)=(4,8,1),\quad(6,7,1).
$$
The metric completions at eight or more cycles keep a fourth trace.

Use the [Clifford filtrations](../spin-reduction.md#the-two-filtrations) with $a$ closed cycles, Clifford degree $2m$, relative order $l$, $L=2a+m+l$ and $f=m-l$. Remove $L<13$ and intact cyclic Lie degrees at least four. At **exactly** thirteen remove also every open path of Lie degree at least three, using the symmetric products of Lie words in the [last-symbol calculation](../spin-six.md#two-adjacent-values-of-the-trace-count). These are differential subspaces. In particular a level-preserving closure against one more skew jet takes open Lie degree $j$ to cyclic degree $j+1$. The contact vanishes on all the exclusions, since
$$
             2\,\#\text{cycles after }B\le 2a+m+5-v=L+5-l-v
$$
for $v$ additional vector vertices. At equality for $L=13$ every path has just one additional partner. A triple at that level is excluded even with six **arbitrary** cyclic spectators. We impose no extra quotient on singleton-only terms.

The bracket on fewer than seven cycles has $L\le11$ after transferring all derivatives off the whole bracket. At seven it has $L=13$. To lose every intact higher trace the bracket must vary a cyclic symmetric product of $j\ge4$ Lie words. Move the adjoints in its varied word off the bracket by invariance. Each acts by derivation on the other $j-1$ words, so the resulting open path has Lie degree $j-1\ge3$. This argument applies also to jets and to linear combinations of cyclic words. Thus no seven-cycle nonmetric term affects the reduced equation. At higher counts only the variations of the displayed fourth traces survive, each giving an exterior triple, at $L=17,15$ respectively.

## The high Clifford error

Allow an extra source only in the second triple equation as specified below. Work first above thirteen. In the equation for the reduced pair every source there is an undifferentiated exterior triple with metric currents. The differential of such a source is in the same subspace, with $f=1$. By consistency modulo $f\ge7$ this differential is zero, so the high error itself is closed.

In degree twenty-five put $x,b,c$ for the counts of singletons, triples and quintuples on the first gauge page. In the quotient under consideration
$$
 \begin{gathered}
      23-h=x+3b+5c+2s,\qquad m=x+b+c,\qquad
      m-l\ge7\ \text{odd},\qquad 2s+m+l>13,\\
              0\le x\le5,\qquad 0\le b\le10,\qquad 0\le c\le1 .
 \end{gathered}
$$
When $s+h+\mathbf1_{l>0}<5$ the first-jet [width bound](../spin-reduction.md#the-two-filtrations) requires $\mathbf1_{x>0}+b+c+s\ge10$. The [two enumerations](nine-spin.py) give [twelve rows](nine-spin.log). Ten have $h\le2$, $s>0$ and $\mathbf1_{x>0}+b+c+l\le7$. Their point groups vanish by the [rank-four contraction](../marked-scaling.md#point-assertion), since the determinant exponent is ten. The other two are
$$
 \begin{array}{c|rrrrrrr}
          h&m&l&x&b&c&s&L\\\hline
          3&8&1&5&3&0&3&15\\
          4&7&0&5&2&0&4&15 .
 \end{array}
$$
In both, factor off the volume $\Lambda^5 E$ of the five singleton directions in the space $E$ of first derivative symbols. This leaves determinant exponent nine.

At three use the [passive calculation](passive.md). Only three nonlinear quadratics or the degree-three linear generator with no nonlinear vectors can remain. Before appending the three horizontal derivative strips of the metric currents, the first two row lengths together must reach $2\cdot9=18$ by interlacing. Each current supplies one potential box before its strip. The upper bound, including one momentum and three exterior triples, is
$$
                   2\cdot3+3+1+2\cdot3=16<18 .
$$
The vector polarizations can only lower the bound. With the linear generator the bound is ten. At four the remaining open type is
$$
               \Lambda^2(\Lambda^3 E)=S_{(2,2,1,1,0)} E .
$$
It has size six and width two with four symmetric currents. This is the $t=3$ case of the [constant-pair comparison](labelled/). All the outgoing tests are within the cutoff. This proves vanishing of the high error above thirteen, first on the order symbols, then in the finite filtration. Subtract its primitive of $f\ge7$ from the pair. This has zero contact and can leave an error at thirteen only in $f\ge7$.

## The last symbol and the two cuts

Apply the [singleton contraction](../spin-reduction.md#removing-the-spinor-derivatives) above thirteen. The representatives of the reduced equation have $l=x=0$ and their differential acts by point transport with no lower-level term. In degree twenty-four the list is
$$
     (h,b,c,s)=(1,0,1,8),(1,1,0,9),(1,3,0,6),
                     (3,0,1,7),(3,1,0,8),(5,1,0,7).
$$
At thirteen retain the cutoff $f\ge7$ as an excluded subspace. At fixed $l$ the [symbol comparison](../spin-six.md#removing-the-remaining-spinor-orders) gives metric currents and singletons only. The quotient on open Lie degrees is used here. The projected contact requires $l=v=0$ and
$$
                2s+x=13,\qquad (h,x,s)=(9,5,4),(9,3,5),(9,1,6).
$$
Replace a singleton by a momentum in all positions and divide by $x$ times the insertion coefficient. Its primitive has $m=x-1,l=1,f=x-2$. The only other visible operation closes a singleton, giving $(x-2,s+1)$. In descending $x$ this removes the whole symbol by boundaries. The reverse operation and insertion are checked on 1682 monomials. All full pair boundaries used here change the pure contact by a boundary by the [first derivative identity](../spin-contact.md).

Above thirteen the three degree-one coefficients are closed. The pure term at $(2,9,1)$ was removed. The rank-four point contraction applies with at most three additional exterior factors. The free quintuple at three has the [oriented primitive with zero source](../spin-seven.md#the-higher-symbols-and-the-two-cuts), leaving only a symmetric sixth trace in the variation of the total wheel. This excludes it in the projection.

For each remaining pure cut write $\int a\wedge C_4$ and for its partner $-4\int w\wedge B_3$, where $B_3=[Q,F,F,F]_4$ in the [bracket convention](five-source.md). Here $a$ is the one-form coefficient after integration by parts and $w$ the two-form coefficient, with $\nabla=d_X+\mathcal L_X$. Use the independent metric currents until the end. Allow the specified source $-4\int\omega^\#\wedge B_3$ on the left of the equation at six, and set $\omega^\#=0$ at four. Then
$$
                      \nabla w=\partial a-\omega^\# .
$$
With $U_0[w]=\mathcal W'_R(M_w)$ the [oriented primitive](../oriented.md#the-primitive) with coefficient ordered first, the two contributions add to
$$
 \mathcal W'_R(M_{\partial a})+J_w\mathcal W(R_S)
  =dU_0[w]+J_w\big(\mathcal W(R)+\mathcal W(R_S)\big)
                    +U_0[\omega^\#].
$$
Here $R,R_S$ are the two initial tangent blocks, $J_w$ the skew variation defined by the triple and $M_w$ its derivative on the three explicit letters. The variation of the total wheel has an intact fourth trace. The last term has a **plus** sign because the coefficient derivative in $dU_0[w]$ is $U_0[\nabla w]$. Thus the full projected contact modulo boundaries is exactly $\pi_9 U_0[\omega^\#]$. For the homogeneous difference it vanishes.

Run `python3 -IB nine-spin.py | cmp - nine-spin.log`.

## The whole last level

The same quotient in fact removes **all** order symbols at thirteen.
This is useful with an ordered source and independent transported
coefficient jets. At fixed cycle count filter by relative order $l$
and take positive gauge splitting cohomology first. After the Lie
projections the only open generators are the five singleton directions,
and the cycles give metric jets. This follows from the open exterior
calculation by the Lie-degree-one projection, and from the cyclic
degree-two comparison, both at fixed order. In particular $m=x\le5$,
so no part of this page is removed by the $f\ge7$ cutoff. Filter
the level by cycle count so same-path closures, which increase it,
are taken after the momentum differential.

With $s$ cycles the anticommutator of insertion and its inverse
replacement is multiplication by
$$
                       x+l=13-2s\in\{1,3,5,7,9,11,13\}.
$$
Every summand is therefore contractible. In detail the insertion
wedges a singleton and differentiates in the corresponding momentum
direction. Its reverse contracts that singleton and multiplies by
the same momentum coordinate, with reciprocal insertion coefficient.
The cross terms cancel by exterior anticommutation, leaving the two
Euler operators. These replacements preserve the total derivative
count and use the same tensor type. The remaining level-preserving
operations are the closures already filtered out and transport.
Take vector count and any assigned labels as the outer finite
filtrations. This proves vanishing with the indicated vector cutoff,
both for ordered operators and after negative transpose. Unlike a
test of the contact at order zero, it also supplies a primitive
for every positive order in this quotient.

The [full replay](last-level.py) checks both compositions and the cutoff on
$$
       39210+20330+9290+3530+1002+170+10=73542
$$
[monomials](last-level.log), in increasing cycle count. Run `python3 -IB last-level.py | cmp - last-level.log`.
