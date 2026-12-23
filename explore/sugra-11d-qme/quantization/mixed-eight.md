# Two exterior letters at eighth order on the mixed open

At $T=13$, weight $65$ and ordinary degree $25$, the [global image](mixed-frame-image.md) on the open of map rank at least four is zero in scalar exterior count two. By the [frame degrees](mixed-low.md) and [the high frame calculation](eight-frame.md), only $h=0,12$ require a calculation. No choice of an order-seven correction is used.

## Two simultaneous bounds

Use the [normalized Laurent quotient](mixed-normal.md) at exterior count zero after removing $x=c_{2,0}$. Here $A=b_{0,2}$ and $B=b_{0,3}$. For an input $A^{-p}F$ let $L$ be the number of commuting letters in the monomial $F$, and write $s=L-p$ for its signed degree. The two gradings require
$$
 \sum e=4T+h,\qquad \sum S=5T+3+2p,
 \qquad J=\sum j=\frac{T+3h/2-3}{2}+s.
$$
The sums run over occurrences of $b_{j,r}$ in $F$.

For any nonzero normalized cocycle take its **least signed degree**, then the **largest pole in that degree**. The part of the differential preserving both values is exactly the non-$x$ linear action on the commuting letters, dropping $B$ at poles greater than one. Indeed every substitution eliminating $B$ decreases the pole, and the signed degree never decreases. Consequently both [leading coefficient inequalities](mixed-poles.md#two-bounds-from-the-linear-action) apply to this particular term, even if some term of larger signed degree has a higher pole. They give
$$
 -\frac{T+3h/2-3}{2}\le s\le\left\lfloor\frac32-\frac{5h}{8}\right\rfloor.
$$
At frame degree zero, the distinct-slope ceilings on $T$ for $p=1,2,3$ are $3,5,9$, excluding all three poles. At frame degree twelve the poles below nine violate the length bound, and the ceilings at $p=9,10,11$ are $1,5,9$. Finally $2p\le3T+2h-3$ at poles greater than one by the $S-2e$ inequality. We obtain
$$
 \begin{array}{c|c|c}
 h &s &p\\\hline
 0 & -5\le s\le1 &4\le p\le18\\
 12 & -14\le s\le-6 &12\le p\le30 .
 \end{array}
$$
These are bounds on a detecting coefficient. All higher signed degrees and lower poles can be omitted from the necessary equations because neither can feed a retained coordinate. Thus restriction to the displayed rectangle injects the cocycle space into the kernel of the truncated differential.

## The ranks

At frame degree twelve first use $-14\le s\le-9$. The three subsequent degrees can be checked separately once this part has vanished. The following bounds over $\mathbb F_{1009}$ lift to the rationals by the nonzero minors, with the [transferred ranks](mixed-normal.md#modular-ranks) added to the initial pivots.

| Frame degree | Signed degrees | Input | Output | Initial pivots | Additional rank | Kernel bound |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | $-5$ through $1$ | 38,891 | 104,199 | 37,357 | 1,533 | 1 |
| 12 | $-14$ through $-9$ | 148,974 | 309,458 | 141,993 | 6,981 | 0 |
| 12 | $-8$ | 70,691 | 255,800 | 70,691 | 0 | 0 |
| 12 | $-7$ | 72,010 | 324,653 | 72,010 | 0 | 0 |
| 12 | $-6$ | 58,231 | 317,440 | 58,231 | 0 | 0 |

At $h=0$ the unique remaining class is supplied by the [punctured period](mixed-period.md). Its quotient image is nonzero because it has no regular representative. Since there is no incoming normalized column here, the kernel dimension bound of one is already sharp. This class is killed on passing back to the regular kernel. At $h=12$ the whole quotient group vanishes. This proves both remaining tests.

## Generator and cutoffs

The [replay](mixed-eight.sh) uses the [closed moment coefficients](mixed-closed.md). For the lower pole cutoff $p_0>1$, a term containing more than $2(p-p_0)$ letters $B$ at pole $p$ cannot return to a retained row. One substitution drops the pole by at least one, removes one $B$, and can differentiate away at most one further $B$. This proves the cutoff on auxiliary rows. In a single-letter replacement each new $A$ costs two units of this bound and each new $B$ costs one.

If the largest signed degree in the interval is $s_1$, put $J_{\max}=(T+3h/2-3)/2+s_1$. Before and after every substitution, a zero-exterior coefficient has $\sum j\le J_{\max}$. A one-exterior coefficient with letter $c_{u,v}$ has $\sum j+u+v\le J_{\max}+2$ by the same two gradings. This bounds the alphabet in the [matrix implementation](mixed-normal.cpp). In particular replacing $b_{j,r}$ with $l$ commuting factors and a letter $c_{u,v}$ requires $u+v\le j+l+1$ since the new commuting indices sum to $j+l+1-u-v$. For an allowed signed-degree increase $k$ one has $l\le k+1$. The [generator](mixed-closed.py) uses these bounds before forming the two compensators. All imposed projections only discard equations or entries unable to reach a retained equation.

Run `bash mixed-eight.sh | cmp - mixed-eight.log` for the [rank output](mixed-eight.log).
