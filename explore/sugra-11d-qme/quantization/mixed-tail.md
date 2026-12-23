# Eighth order at exterior counts nine and above

Every global class in $H^{25}_{f=0}(E(5|10))_{65}$ has zero restriction in scalar exterior counts $n\ge9$ on the [open of map rank at least four](mixed-gluing.md). This statement concerns the global image on the open. It holds independently of any lower interaction.

The [high frame calculation](eight-frame.md) leaves frame degrees $h=0,5,7,9,12$. The [regular scalar weights](mixed-low.md) require
$$
 S=65,\qquad e=48+h,\qquad n+h=2\pmod4 .
$$
The fifteen smallest distinct exterior excesses sum to $67>60$, and subsequent excesses are positive. On the [punctured frame](mixed-tower.md#exterior-degree-one-of-the-ordinary-scalar-complex), $n=v+\epsilon$ would require $v\ge8$ distinct nonnegative vertical indices summing to $13$. Their minimum sum is $28$. Thus the punctured group vanishes in the entire range.

## Pole bounds

By the [leading-pole test](mixed-exterior.md#a-pole-test-at-arbitrary-exterior-count), at pole $p$ one needs $n-2$ exterior letters other than $x=c_{2,0}$, with total coefficient weights $e=52+h$ and $S=68+2p$. At $p=1$ the commuting letters satisfy $2S-5e\le0$. At $p>1$ omit $B=b_{0,3}$, so $2S-4e\le0$ as well. The two entries on an exterior letter $c_{u,v}$ are
$$
 2S-5e=25-8u-12v,\qquad 2S-4e=18-6u-8v .
$$
Summing the largest $n-2$ values separately gives the upper bounds below. The last two columns give the required values at $p=1$ and $p=2$. For larger $p$ the last column increases by four per pole.

| $n$ | $h$ | Maximal $2S-5e$ | Maximal $2S-4e$ | Required at one | Required at two |
|---:|---:|---:|---:|---:|---:|
| 9 | 5 | $-69$ | $-52$ | $-145$ | $-84$ |
| 9 | 9 | $-69$ | $-52$ | $-165$ | $-100$ |
| 10 | 0 | $-92$ | $-68$ | $-120$ | $-64$ |
| 10 | 12 | $-92$ | $-68$ | $-180$ | $-112$ |
| 11 | 7 | $-115$ | $-86$ | $-155$ | $-92$ |
| 13 | 5 | $-169$ | $-124$ | $-145$ | $-84$ |
| 13 | 9 | $-169$ | $-124$ | $-165$ | $-100$ |
| 14 | 12 | $-200$ | $-146$ | $-180$ | $-112$ |

This excludes the last three rows. The other five give the pole ranges in the rank table below.

## A filtration by commuting indices

At fixed pole use the differential $D_p$ of the leading-pole test. The number $L$ of commuting letters never decreases. At fixed $L$, order the words next by decreasing sum of the indices $j$ in $b_{j,r}$, then by increasing multiplicity of $c_{3,0}$. In the [moment differential](mixed-regular.md#the-finite-differential) every length-preserving term varying $b_{j,r}$ has the form
$$
 c_{u,v}\,b_{j+2-u-v,r+u-1}.
$$
Indeed the compensation term has at least two commuting factors, and the direct term uses the moment of indices $r+u-1,j+r-v+1$. Since $x=0$, one has $u+v\ge3$. Thus the total $j$ strictly decreases. The exterior variation at fixed length has no commuting factor. It cannot remove $c_{3,0}$ because the only two first indices in its bracket would both be $2$ and one second index would have to be zero. This gives a triangular differential whose diagonal acts on the exterior part alone. Within each grade group equal commuting words together.

Use the [two consecutive ranks](mixed-normal.md#modular-ranks) over $\mathbb F_{1009}$, including transferred ranks when needed. At $(n,h,p)=(9,9,1),(10,12,1)$ retain the full differential for $9\le L\le12$. For all other lengths and poles the length-preserving part suffices. These are successive associated graded tests because $L$ never decreases. For example the first coupled interval has
$$
 107611+28919+162=136692 .
$$
The first two terms are the diagonal ranks, the last is the additional incoming rank. Summing all tests gives

| $n$ | $h$ | Poles | Middle dimension | Incoming rank | Outgoing rank |
|---:|---:|---:|---:|---:|---:|
| 9 | 5 | 1–10 | 528057 | 504313 | 23744 |
| 9 | 9 | 1–14 | 4036530 | 3722327 | 314203 |
| 10 | 0 | 1 | 1028 | 1027 | 1 |
| 10 | 12 | 1–13 | 2810684 | 2677988 | 132696 |
| 11 | 7 | 1–3 | 7816 | 7795 | 21 |

Both ranks lift as lower bounds over the rationals. Their sum exhausts every middle space and the consecutive differentials compose to zero. Passing up through the length filtration and descending through the poles proves the claim.

The [rank routine](mixed-normal.cpp) uses `--linear-pole` for fixed length and `--leading-pole` for the coupled intervals. The three spaces have at least six exterior letters, of minimum total excess $12$. Omitting a single exterior letter leaves at least five of minimum total excess $7$, or at least six if $n\ge10$. This bounds the alphabet. The [independent count](mixed-tail.py) multiplies exterior and symmetric characters and checks all three dimensions on each interval. It also checks that all nonempty middle lengths at all possible poles were tested exactly once.

Run `bash mixed-tail.sh | cmp - mixed-tail.log` for the [full rank replay](mixed-tail.log).
