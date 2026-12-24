# Plane degree ten at weights 46 through 66

Together with [the uniform calculation](../plane-ten/) this proves, for formal Hamiltonians on the plane modulo constants and $E=-pq$,
$$
 H^{10}(L,E)_w=H^{10}(L,\mathfrak{sl}_2)_w=H^{10}(L)_w=0
                 \qquad(w\ge46).
$$
Odd weights have no Cartan-invariant cochains. The [Cartan comparison](../plane-witt.md) and [relative degree seven](../plane-seven.md) give the other two assertions.

## The finite interval

Write $w=2T$ with $23\le T\le33$. Use the [same systems](../plane-ten/#the-coefficient-systems) with $m$ transverse inputs, $b$ independent blocks and $s$ tails. In ordinary degree $j$ with mark indicator $h=0,1$ they have
$$
 e=T+s-h,\quad q=j-1-m-b-s-h,\quad
 D=T+1-b+2m-\binom m2-ms+d+h .
$$
Here $e$ is moment degree and $D-k$ is polynomial degree at positive Witt weight $k$.

For $j=10$, $h=0$, the [several-variable proof](../plane-ten/#several-noncentral-variables) applies to all $m\ge5$ from $T=23$. Indeed at $m=5$ with one block the lower bounds over $s=0,1,2,3$ are $23,18,13,8$. With two blocks the bounds are $22,17,12$, with three blocks $21,16$ and with four blocks $20$. Each exceeds the required threshold, including the [variable-block tests](../plane-ten/#variable-block-coefficients). At $m=6$ the least degree at two tails is $8$, and in the two-variable recurrence with an ordinary block it is $13$. At $m=7,8$ the least degrees are $9,11$ respectively. The same arguments at $m=4$ apply from $T=25$. In particular at one block and zero tails $D\ge27$, at one tail $D\ge23$, and at two blocks without tails $D\ge26$.

For $m=2,3$ and also $m=4$ at $T=23,24$, the [finite replay](middle.py) uses the [bracket contraction and marked maps](../plane-witt-64-68/) at prime 251. Let $C_m$ be the transverse layer including its shift. For the sequence
$$
 H^9(C_{m-1})\longrightarrow H^{10}(C_m)\longrightarrow H^{11}(C_{m+1})
$$
the following entries are both upper bounds on the second kernel and lower bounds on the first rank.
$$
\begin{array}{c|rrrrrrrrrrr}
T&23&24&25&26&27&28&29&30&31&32&33\\ \hline
m=2&0&0&0&0&0&0&0&0&0&0&0\\
m=3&2&2&2&2&1&1&1&0&1&1&1\\
m=4&4&0&0&0&0&0&0&0&0&0&0
\end{array}
$$
The composite is zero, giving exactness everywhere.

For the upper bounds use the [one-block map](../plane-witt-mark.md) and [two-block map](../plane-witt-pair.md), with the special case at weight 48 below. Each unmarked middle dimension minus both adjacent ranks and the verified marked gain bounds the kernel before restoring the indicated multiplicity. The [transcript](middle.log) checks vanishing in the preceding marked degree at every higher tail count and at the same marked tail count $s+1$ for all active degrees at least the one in question. A smaller active degree there cannot provide the relevant incoming differential. Thus the [cone and filtration argument](../plane-witt-pair.md#detection-and-ranks) applies.

For the lower bounds the only degree-nine sources are one-block terms. Their Euler dimensions are computed by testing every other positive Witt degree for exactness. On their transverse layers ordinary degree eight vanishes, and ordinary degree ten has no term at the source tail count or below. These classes therefore lift independently by the [incoming-rank argument](../plane-witt-incoming.md). The marked tests detect each of them.

## Weight 48

At $T=24$, $m=2$ the degree-ten terms are at $s=4,6$. Their bounds are $24-1-22=1$ and $1-0-0=1$. The six-tail term has no positive Witt input. As in the [full calculation at weight 34](../plane-nine/weight34.md), retain the two translations. Use the entire marked map from at least five marked tails into at least four unmarked tails. These are chain subcomplexes, and the restriction of the map follows from the [tail inequality](../plane-witt-mark.md#marking-one-transverse-argument). Dually a class vanishing on this unmarked subcomplex would be supported on at most three tails, where degree ten is already zero.

Keep the variables and signs of the weight-34 calculation. If $n_A$ denotes the number of positive horizontal arguments, the vertical exponent $c$ and the horizontal budget in degree $j$ are
$$
 c=23+n_A-h,\qquad a+z+\sum_{\rm positive} i=27+h,
 \qquad \#\{\text{positive arguments}\}=j-4-h.
$$
Here $a$ is the horizontal difference exponent and $z$ the mark exponent, zero without a mark. Use positive fields, optionally the active derivative $v$, then the strictly ordered tails $v^k-xv^{k-1}$ with $k\ge2$. Expansion into ordinary horizontal monomials is injective by the monic leading terms. The [replay](weight48.py) uses the same preserving actions, swap and full transverse bracket as at weight 34.

On the ordered unmarked subcomplex the [ranks](weight48.log) at 251 satisfy
$$
 \dim C_{11}=689,\quad
 \operatorname{rank}\partial_{12}=152,\qquad
 \operatorname{rank}\partial_{11}=537 .
$$
Since $152+537=689$, both ranks are exact over the rationals. The marked degree-eleven boundary has rank 176, the full preceding dimension. Hence cycles found by column elimination lift over the localization at 251 by solving with a unit minor. At zero-based columns 295 and 305 subtract the swaps, take the full marked map and subtract the output swaps. Both alternating cycles have zero original boundary, and adjoining their images increases the ordered unmarked incoming rank to 539. Thus the gain over the rationals is at least two as well. The alternating subcomplex is a direct summand, so both classes are detected. This proves the stated zero kernel.

Run the following with Python, SymPy and a C++20 compiler.
```sh
python3 -IB middle.py | cmp - middle.log
python3 -IB weight48.py | cmp - weight48.log
```
