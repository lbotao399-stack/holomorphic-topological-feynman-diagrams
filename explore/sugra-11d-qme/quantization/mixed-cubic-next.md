# The two-exterior component at orders thirteen and fourteen

Apply the [three-slot test](mixed-cubic-slots.md) at $T=23,25$. It removes the entire scalar exterior count two of the absolute obstruction on the map-rank-four open, in all three [possible frame degrees](mixed-low.md). The assertion concerns the restriction of any class. It requires no choice of lower interactions.

For an excess $4T-4+h$ the cubic weight is $w=5(T-1)/2+5h/4$ and $d_0=w/5-1+h/2$. The joint system of corrected pairs and three-slot coefficient rows through first-slot weight $m$ has the following ranks modulo $1009$.

| $T$ | $h$ | $w$ | $d_0$ | $m$ | Pair rank | Columns | Combined rank |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 23 | 0 | 55 | 10 | 18 | 140 | 6202 | 6201 |
| 25 | 0 | 60 | 11 | 20 | 182 | 9144 | 9143 |
| 23 | 12 | 70 | 19 | 1 | 770 | 978 | 978 |
| 25 | 12 | 75 | 20 | 4 | 880 | 4279 | 4279 |
| 23 | 16 | 75 | 22 | 1 | 1144 | 1183 | 1183 |
| 25 | 16 | 80 | 23 | 1 | 1300 | 1428 | 1428 |

At $h=0$ these columns include every term of polynomial degree at most three. If the least degree $L$ were at least four, freeze $L-3$ slots of least available weight, using the [Jacobian minor](mixed-symbol.md#a-minor-at-every-cubic-weight). The remaining three-slot polynomial of weight $v$ must pass the pure test at
$$
 6\le v\le w-2(L-3),\qquad
 D=\left\lceil d_0+L-1-\frac{w-v}{6}\right\rceil .
$$
In particular $6D-v$ is at least $23,24$ respectively. The pure tests at $D=\lceil(c+v)/6\rceil$ are injective with $c=21$ through $v=48$ by [the earlier calculation](mixed-cubic-slots.md#higher-polynomial-degrees), $c=23$ for $49\le v\le53$, and $c=24$ for $54\le v\le58$. This bounds the space of allowed cubic invariants by one dimension. The [period](mixed-period.md) realizes that dimension in the punctured connecting image, leaving zero regular kernel in the [support sequence](mixed-cubic.md#image-and-injectivity).

For $h>0$ the joint ranks force $L\ge3$ for any surviving invariant. At $h=12$, $L=3$, first impose the pure three-slot rows at $D=d_0+2$ through $m=w-64$. These are injective on the columns with least weight at most $m$, with ranks 4687 and 12139. All factors then have weight at least $w-63$. Freezing a least slot leaves a pair of weight $v\le63$. For $h=12$, $L\ge4$ and for $h=16$, $L\ge3$, freeze directly to a pair. In the same formula for $D$ the lower bounds are

| $h$ | $w$ | $L$ | Maximum $v$ | Lower bound on $6D-v$ |
|---:|---:|---:|---:|---:|
| 12 | 70 | 3 | 63 | 56 |
| 12 | 75 | 3 | 63 | 57 |
| 12 | 70 | $\ge4$ | 66 | 62 |
| 12 | 75 | $\ge4$ | 71 | 63 |
| 16 | 75 | $\ge3$ | 73 | 69 |
| 16 | 80 | $\ge3$ | 78 | 70 |

The earlier pair tests suffice through $v=63$. Above that range the pure pair tests are injective at $D=\lceil(c+v)/6\rceil$, using successively $c=62,63,69,70$ through $v=66,71,73,78$. This excludes every higher leading degree. The [regular frame inclusion](mixed-gluing.md) now gives the claim.

The [replay](mixed-cubic-next.py) uses the existing [coefficient generator](mixed-cubic-slots.py) and [sparse elimination](mixed-cubic-slots.cpp). All modular minor and denominator checks have the same justification as in the three-slot test.

~~~sh
python3 -IB mixed-cubic-next.py | cmp - mixed-cubic-next.log
~~~
