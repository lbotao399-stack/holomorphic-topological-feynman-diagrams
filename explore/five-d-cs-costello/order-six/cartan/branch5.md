# Both rank powers on the two nonplanar marked cores

After the [five adjacent integrations](adjacent5.md#the-length-choices)
the $N^2,N^4$ coefficients remain linearly independent over the
reals on core zero and separately on core two. The $N^6$ weight
vanishes on these nonplanar cores. Together with the
[cube calculation](full5.md) this gives rank seven on the three
adjacent domains separately, with the stated fixed relabelings.

## Exterior edges and values

Use the original zero-based labels throughout this table.
The seven fixed lengths are in increasing order of exterior
edge number. The weighted values include the position factor
$\pi$ and distinguished square root, before $1/(6\pi^3)$.

| Core | Integrated edges | Fixed lengths | Selected exterior edges |
|---:|---|---|---|
| 0 | 0,1,2,3,11 | 3,3,1,2,1,3,1 | 6,8 |
| 2 | 0,1,2,7,11 | 2,1,1,1,2,1,1 | 5,9 |

On each line the integrated and selected edges together form
a spanning tree. Thus each selected square root singles out
a row of the [analytic decomposition](full5.md#independence-from-a-spanning-tree).
Any dependence between rank powers of the full five-length
answer would hold separately on both rows.

In the next table each entry $m$ represents the strict interval
$(m,m+1)$ for $10^{24}$ times the corresponding row coefficient.
The trivalent indices specify **all** placements assigned the
given distinguished edge by the adjacent isomorphisms.

| Core | Edge | Trivalent indices | $N^2$ | $N^4$ |
|---:|---:|---|---:|---:|
| 0 | 6 | 338 | -590898203565 | 202691825641 |
| 0 | 8 | 217,219 | -3089802812957 | -138432219642 |
| 2 | 5 | 171,176,175 | 92068831586945 | -44506955914214 |
| 2 | 9 | 121 | -91927639425385 | 26450877381832 |

The determinants are positive on core zero and negative on core two by interval
multiplication. This establishes the stated ranks. The four rows
give seven integrated physical placements in groups. Other rows
still enter the values of these cores, and the six exterior
projective integrations remain.

## Reproducible certification

Use the [cube reconstruction](full5.md#exact-recovery-and-bounds).
The [receipt](branch5.json) gives the edge order used internally,
so the five variable edges occupy slots $0,1,2,7,10$ and the
last slot is fixed at one. This is a permutation in the original
signed position rule, with its sign included when forming the
determinants. The two selected lengths are one in each case.
The first five [lift primes](lift.py) suffice for signed recovery
of each placement before its rational bracket weight. The
absolute bounds for the moment-cleared samples are
$$
 254270016000\cdot U_{\max}^5\, L\cdot3\cdot 7^3,
 \qquad
 (U_{\max},L)=(214958,864),\ (89868,544)
$$
respectively. Here $L$ bounds the sum of absolute determinant
coefficients. All lengths in the interpolation settings are at
most seven, and the displayed maxima for $U$ use monotonicity
with all five variable lengths set to seven. For each singleton
row the second entry is obtained with its exact bracket ratio.
The other two rows are evaluated in both columns by the four
tripod functions, as on the cube.

Use the [compact squares](signed5.md#compact-squares-and-cancellation-at-the-origin)
with $(u,v)=(54/53,65/53),(8/13,19/26)$ respectively.
The pencil bounds on disks use radius $1/10$ and the same
circle $|r|=1/20$. The sole decreasing compact pencil is
$\widehat B_1=(3510-648r^4q^2)/53$ on core zero. Its relative
variation is bounded by
$$
 \frac{648}{3510-648}
 \max\left((11/10)^4-1,\ (11/10)^2/20^4\right)<3/10 .
$$
Use the real minimum at $(1,1)$ and maximum at $(0,0)$ for
this pencil. The remaining relative variations are checked
as in the [cube estimate](signed5.md#uniform-bound-and-certified-integration).
Now $|Q|<15/2$ for each quotient in the arctangent arguments
$rQ$. Therefore $1/16<41/50-3/4\le |1\pm\mathrm i rQ|<37/4$.
Both logarithms still have magnitude below seven, giving nine
as a common angle bound. The same proof of removability applies
to every placement and both finite sums. A common analytic
bound on each unscaled density before $\pi$ is $10^{40}$.

Use 384-bit balls and 79 Gauss–Legendre nodes on each of
15 subintervals. The combined error in either column before
$\pi$ and the singleton bracket ratio is bounded by
$$
 8\cdot10^{40}3^{-158}/(1-1/3)<10^{-30}.
$$
The [replay](branch5.py) starts from the [folded stream](fold.md#replay-and-rank-scope).
It records per-prime digests and supports reusing the prime
files with an optional cache directory.

~~~sh
python3 -B branch5.py /tmp/fold.jsonl --cache /tmp | cmp - branch5.json
~~~
