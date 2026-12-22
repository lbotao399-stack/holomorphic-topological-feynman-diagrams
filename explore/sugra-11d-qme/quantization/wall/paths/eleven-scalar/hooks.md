# Translation generators for up to four vectors

Use the [two-copy calculation](../higher/cycles.md), with transport as in the [one-current computation](../eleven-cycle/). At total degree twenty-seven, let $h$ be the vector count and $b_2,b_4$ the numbers of closed two- and four-forms in the second copy. The gauge degree $Q$ on the first complex $G$ satisfies
$$
                    Q=27-h-2b_2-4b_4\ge19 .
$$
At determinant order eleven the associated transport terms vanish for $0\le h\le3$. At $h=4$ only $Q=19$, $b_2=2$ requires a separate [two-current test](../eleven-two/).

## Necessary spatial types

Filter by the number of cycles in the second copy and take gauge cohomology. Move all derivatives from the translation generators of $H^Q(G)$ to the vector and current slots. Use the [filtration by generator degree](../eleven/#passing-from-point-rows-to-transport-coefficients). On the associated complex each generator is a finite linear representation on which higher jets act trivially. The currents keep their full Lie derivatives. Generator types are bounded by the [calculation modulo translations](../higher/translation.md).

At positive vector count, it suffices to test a closed point cochain on one divergence-free field of Taylor order one or two by Cartan's identity and [generation](../README.md#the-three-terms-in-total-degree-twenty-one). Each upper vector polarization gives a box on the target side. Each unrestricted vector supplies one horizontal strip, and the tested one supplies a horizontal strip of length at most two. Each current supplies a vertical strip of its exterior degree and one arbitrary horizontal strip. Dropping the divergence and closure equations gives upper bounds.

Thus start from $(11^5)$, add $h$ individual boxes by Pieri, remove $\max(0,h-1)+b_2+b_4$ arbitrary horizontal strips, remove another of size at most two for $h>0$, and remove the indicated vertical strips. Use two alternative tests.

* For $h=0,b_2=1$, jets of a closed two-form have hook type $(k,1)$ for $k\ge1$, by the polynomial Poincaré lemma and Pieri. Its complement is $(11,11,11,10,v)$ for $0\le v\le10$.
* For $h=1$ without currents, express the vector as the divergence of a skew potential and integrate off that potential. The point tensor on $H^{26}(G)$ needs type $(12,12,11,11,11)$ by the [skew-potential injection](../README.md#the-three-terms-in-total-degree-twenty-one). Removing its translation strip gives $(12,j,11,11,v)$ for $11\le j\le12$, $0\le v\le11$.

For $Q=19,20$ use the [degree-nineteen](../nineteen.md) and [degree-twenty](../eleven-cycle/#the-translation-generators-of-gauge-degree-twenty) generator width bound five. The table gives the maximal width including the low vector insertion and the number of unrestricted horizontal strips.
$$
\begin{array}{r|r|c|r|r}
h&Q&\text{current degrees}&\text{width}&\text{strips}\\\hline
0&19&2+2+2+2,\ 2+2+4,\ 4+4&9&4\\
1&20&2+2+2,\ 2+4&10&3\\
2&19&2+2+2,\ 2+4&10&4\\
3&20&2+2,\ 4&9&4\\
4&19&4&8&4
\end{array}
$$
All widths are below eleven and four horizontal strips cannot fill a new column of height five. For $h=4,Q=19$ with two two-forms there would be five unrestricted strips.

## Highest coefficients with a spectator

For a candidate generator type $w=(w_0,\ldots,w_4)$ use the [scalar calculation](README.md) with
$$
             N=w_0,\qquad \tau=(N-w_4,\ldots,N-w_0).
$$
Tensor with a spectator $S_\tau E$ and test for $(\det E)^N$. This detects exactly type $w$. In (3) of that calculation the required combined mark and spectator type is $\mu=(N-3-\alpha_4,\ldots,N-3-\alpha_0)$. A highest vector is determined by its coefficient on the spectator highest vector. That coefficient can be any marked polynomial of weight $\mu-\tau$ annihilated by
$$
              E_{i,i+1}^{\tau_i-\tau_{i+1}+1},\qquad 0\le i<4 .
$$
Indeed by tensor adjunction the highest equations give a homomorphism for the upper triangular algebra from the dual spectator twisted by weight $\mu$. The functional on the highest vector generates this module as a lowest vector. The simple-root powers above present that cyclic module by the lowest-weight presentation. Only lowering operators occur in the spatial Pieri recursion, so no lower spectator term can feed the highest coefficient. Weight multiplicities use the alternation of the marked character times the Weyl numerator of $\tau$.

To enumerate candidates use the shuffles of (3) with paired lengths $z_0,\ldots,z_3$. The equation for $d$ is
$$
    \sum_{\substack{i\in I\\\text{spatial positions}}}z_{\lfloor i/2\rfloor}
       -\sum_{\substack{j=0,\ldots,3\\\text{pairs}}}z_j=d.
$$
For $Q\le25$, $m\le6$, hence the first spatial index is at most one. This bounds $z_0$ by $11+h$ when the final width is at most $11+h$. Add back the determinant cube and the marked vertical strips. The [program](hooks.py) intersects these types with the removal test above and takes unions for each $Q$, adding the two alternative tests separately. The case $Q=27$ is the [scalar integral](README.md) itself.

## Two differentials

The [ranks](replay.log) are
$$
\begin{array}{r|r|r|r|r|r}
 Q &\text{types}&\text{incoming}&\text{dimension}&\text{outgoing}&
                \text{second differential}\\\hline
21&21&0&16&16&0\\
22&1&0&1&1&0\\
23&19&0&10&10&0\\
24&139&0&115&115&0\\
25&100&6&458&448&4\\
26&24&31&1524&1478&15
\end{array}
$$
Each remaining line is isolated at fixed spectator, head excess, paired partition and list of costs. In its group there is no preceding term and it is the sole term at the tested degree. All have shuffle $(0,1,2,3,7)$ and $z_1-z_2=1$. There is no first differential out of this shuffle.

Use the [double move](README.md#the-remaining-line) across positions three and four to shuffle $(0,1,2,4,7)$. The old exterior product contains the three omissions on spatial row four. The new omission has spatial row three and colour row zero. The exchanged root string has length one by $z_1-z_2=1$. Each old reverse action kills the original extremal vector. The new reverse action produces the target extremal vector, which has only one extra unoccupied inverted pair before adding the new omission. This proves the nonzero coefficient of the square. The two Pieri steps now use spatial mark row one and colour row zero. The program reconstructs the full coefficient vector in the target highest spaces, verifies closure and detects a nonzero component at each prime. No first differential can hit it, since the source is the unique term in its group at the preceding degree. This exhausts the dimensions in the table.
