# Frame degree zero at eighth order on the mixed open

At principal weight $65$ and ordinary degree $25$, the frame-degree-zero component of every global class supported at $f=F_0=0$ vanishes on the [open of map rank at least four](mixed-gluing.md). In particular the relative image vanishes there. This does not require a seventh-order extension.

By the [weight congruence](mixed-low.md) the scalar exterior count $n$ is two modulo four. The [period comparison](mixed-eight.md) removes count two in the regular kernel. The [higher exterior calculation](mixed-tail.md) removes counts ten and above. It remains to prove the regular scalar vanishing
$$
                   H^6(C;48)=0\qquad(S=65).
$$

On the [punctured chart](mixed-tower.md#exterior-degree-one-of-the-ordinary-scalar-complex), $v+\epsilon=6$ implies $52-3v-\epsilon\le36$. Thus the punctured group in excess $48$ is zero. At pole $p$ the [leading-pole test](mixed-exterior.md#a-pole-test-at-arbitrary-exterior-count) now requires four exterior letters other than $x=c_{2,0}$, with total coefficient weights
$$
                    e=52,\qquad S=68+2p .
$$
The four largest exterior values of $S-2e$ are $0,-1,-3,-4$. At $p>1$ every allowed commuting letter has $S-2e\le0$. Consequently
$$
                    68+2p\le 2\cdot52-8=96,\qquad p\le14.
$$

## The two ranks at each length

At fixed pole use the number $L$ of commuting letters as in the [higher counts](mixed-tail.md#a-filtration-by-commuting-indices). Within a fixed length, order by decreasing sum of $\max(j-1,0)$ over occurrences of $b_{j,r}$. This sum never increases. The only linear commuting variation which can preserve the sum changes $j=1$ to $j=0$. Include this variation in the diagonal maps.

At $p=1$ use the length-preserving map through $L=5$. For $6\le L\le12$ compute incoming ranks on the entire interval $[6,12]$. For the outgoing transpose keep its diagonal pivots at lengths six and seven, use length eight alone, and then use the full interval $[9,13]$. The [overlapping interval argument](mixed-normal.md#overlapping-signed-intervals) applies because $L-p$ differs from $L$ by a constant. An incoming image whose first nonzero term is at $L$ pairs to zero there with every transposed outgoing image whose last nonzero term is at $L$. These lower bounds are compatible even when the two intervals differ.

The output has nineteen words at length thirteen. Including them raises the outgoing bound at length nine from $46712$ to $46713$. The resulting rank sums are

| $L$ | Dimension | Incoming | Outgoing |
|---:|---:|---:|---:|
| 1 | 62 | 61 | 1 |
| 2 | 2265 | 2132 | 133 |
| 3 | 23455 | 21268 | 2187 |
| 4 | 103572 | 89565 | 14007 |
| 5 | 241369 | 196830 | 44539 |
| 6 | 337576 | 254736 | 82840 |
| 7 | 310527 | 211260 | 99267 |
| 8 | 199473 | 118040 | 81433 |
| 9 | 92151 | 45438 | 46713 |
| 10 | 30068 | 11947 | 18121 |
| 11 | 6290 | 1993 | 4297 |
| 12 | 603 | 123 | 480 |

At poles two and three retain the full differential on $5\le L\le p+7$. For the other lengths and higher poles the length-preserving calculation suffices. The [rank replay](mixed-zero.log) over $\mathbb F_{1009}$ gives

| Poles | Dimension | Incoming | Outgoing |
|---:|---:|---:|---:|
| 1 | 1347411 | 953393 | 394018 |
| 2 | 198075 | 171597 | 26478 |
| 3 | 120989 | 108730 | 12259 |
| 4 through 14 | 129711 | 121657 | 8054 |
| Total | 1796186 | 1355377 | 440809 |

All denominators are units at this prime, so the ranks are lower bounds in characteristic zero. Each middle space is exhausted. Descending the poles proves the claim.

## Checking the finite calculation

The [independent character count](mixed-zero.py) checks the three dimensions at every interval, takes the larger available rank on each side and verifies exactness at every middle length. For the [letter enumeration](mixed-normal.cpp), each exterior letter $c_{u,v}$ has $S-e=2-u\le0$, and each commuting letter has $e\ge 2(S-e)/3$. If the total excess in a row is at most $E$ and the other exterior letters have excess at least $m$, then
$$
 3e(c_{u,v})+2u\le5E-3m-2S+4 .
$$
Indeed the commuting letters supply at least $S-E-2+u$ in $S-e$. This gives the additional alphabet cutoff. The same bound also applies to the higher exterior tests.

The largest transfer has $15265$ coordinates after the initial diagonal eliminations. The [panel routine](mixed-panel.hpp) works in blocks of $192$ columns. Within each block record the row swaps, normalizations and eliminations. Apply these to the pivot tails, reduce the answers modulo the prime, then add the corresponding products to the remaining rows. Each product sum uses nonnegative integer residues and is bounded by $192\cdot1008^2+1008<2^{31}$. It is therefore exact both with the portable integer-valued loop and with a binary64 matrix product. The [independent check](mixed-panel.cpp) compares every pivot column against ordinary column elimination, including rank-deficient and rectangular matrices.

Run `bash mixed-zero.sh | cmp - mixed-zero.log`. The largest matrix uses the same [projected rank argument](mixed-normal.md#modular-ranks) as the smaller ones.
