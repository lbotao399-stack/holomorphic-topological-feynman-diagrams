# Ordered first and second readings on 21 original bulk graphs

[Common rank check](first_last.py) · [Combined data](first_last.json) ·
[All 210 pairs](pair_twenty_one.md)

For each of the following **21 graphs**, independently, assign to
each slot of an ordered list of length at least two any nonzero
balanced charge on sites $8,9,10,11$. Vary the original edge
label in each slot, allowing repetitions. The integrated products
span all five formal coordinates
$1,\zeta(3),\zeta(5),\zeta(3)^2,\zeta(7)$ over every field of
characteristic zero. This concerns the coefficient vectors and
does not require algebraic independence of period values.

| Graphs | Original square calculations |
|---|---|
| 82, 90, 96, 127 | [Direct transfers and an exterior square](z5_quadratic.md) |
| 76, 95, 144 | [One coefficient on the degree-ten orbit](one_square.md) |
| 149, 156, 157 | [Direct edge from 8 to 9](z5_end.md) |
| 116 | [Path derivative](radial_116.md) |
| 130, 135, 146, 148, 151, 182 | [130](unit_130.md), [135](unit_135.md), [146](unit_146.md), [148](unit_148.md), [151](unit_151.md), [182](unit_182.md) |
| 109, 152, 154, 196 | The four integrals below |

At length one each has ten exceptional projective directions of
rank four. Counted over graphs there are 102 real exceptional
directions, with at least one on each graph. Length two is
therefore sharp over the reals. The only rational exception is
the $9\to10$ dipole on graph 82.

## Four first tensors

Use the [original sign convention](README.md) and the three
injections at $8,9,10$ against 11. Number slots from zero in
edge-major order. Write $K[W]$ for the signed integral of $W$,
$K=K[1]$, and $F_j$ for the integrated current at slot $j$.
There are 36 incidence equations of rank 33 on each graph.
If $d$ is the unit dipole along edge 15, its response there
has mean $3/8$ by the [chain law](chain_omissions.md). This
determines the last free entry from fourteen integrations.

| Graph | Edge 15 | Remaining equation | Integrated slots |
|---|---|---|---|
| [109](current_109.json) | $9\to10$ | $F_{46}-F_{47}=3K/8$ | 18–20, 33–38, 42–46 |
| [152](current_152.json) | $8\to9$ | $F_{45}-F_{46}=3K/8$ | 21–23, 36–44, 46–47 |
| [154](current_154.json) | $8\to9$ | $F_{45}-F_{46}=3K/8$ | 21–23, 36–44, 46–47 |
| [196](current_196.json) | $10\to11$ | $F_{47}=3K/8$ | 12–14, 30–38, 45–46 |

Use the [two-star contraction](z5_first.md) on 109 and 154,
and the [two-path distance basis](paired_basis.md) on 152 and
196. All scalar terms have denominator power nine. The plane
integrals have zero residual diagonal contribution. The sign
counts use rational Euler bounds.

| Graph | Star centers | Bare terms | Before stars | After stars | Plane rows | Positive | Negative |
|---|---|---:|---:|---:|---:|---:|---:|
| 109 | 0, 5 | 169,204 | 11,895,792 | 2,417,515 | 133,000 | 17 | 31 |
| 152 | 0 | 109,657 | 11,883,743 | 8,487,364 | 419,868 | 24 | 24 |
| 154 | 0, 4 | 153,151 | 14,587,804 | 4,192,901 | 184,841 | 22 | 26 |
| 196 | 2 | 95,905 | 9,600,792 | 4,518,143 | 315,269 | 17 | 31 |
| Total | | 527,917 | 47,968,131 | 19,615,923 | 1,052,978 | 80 | 112 |

## Four direct squares

Let $Z$ be the response on edge 15, $e_i$ the injection at
$8+i$ against 11 and $S=(a,b,c,-a-b-c)$. Use the decomposition
$S=s d+u e_i+v e_j$. In each case compute $K[Z(e_i)^2]$.

| Graph | $(i,j)$ | $(s,u,v)$ | Separating forests | Groups | Power blocks | Before stars | After stars | Plane rows |
|---|---|---|---:|---:|---:|---:|---:|---:|
| [109](unit_109.json) | $(0,2)$ | $(b,a,b+c)$ | 2,130 | 60 | 180 | 2,103,193 | 319,038 | 10,264 |
| [152](unit_152.json) | $(1,2)$ | $(a,a+b,c)$ | 2,215 | 66 | 174 | 2,270,503 | 1,409,680 | 35,979 |
| [154](unit_154.json) | $(1,2)$ | $(a,a+b,c)$ | 2,212 | 66 | 174 | 2,801,021 | 649,826 | 15,531 |
| [196](unit_196.json) | $(0,1)$ | $(c,a,b)$ | 2,488 | 66 | 97 | 2,312,164 | 1,015,666 | 26,066 |
| Total | | | 9,045 | 258 | 625 | 9,486,881 | 3,394,210 | 87,840 |

Apply the [resistance derivative](z5_quadratic.md#resistance-derivative-at-the-original-graph)
and the [chain integral before the forest sum](unit_151.md#chain-compression-before-the-forest-sum).
In particular the two-forest complement contributes $4/9$
when it contains edge 15 and $-4/9$ otherwise. The minimum
surplus for the derivative is two on all four sets of 102 cuts.
The linked square records give every rational coefficient and
the scalar and plane hashes.

## Common proof of ordered rank

First use the [degree-ten elimination](one_square.md) on 109,
152, 154 and 196. Modulo $K$ the original linear rows have
a five-element basis. The maximal minors have no projective
zero at $b=0$. On $(a,b,c)=(x,1,y)$ the ideal is
$(f(x),y-h(x))$ for an irreducible decic $f$. The three-column
minor check gives rank exactly three there, hence four including
$K$. Squarefree reductions with a ten-cycle, a nine-cycle and
one even cycle of length two give $S_{10}$.

| Graph | Basis labels | Primes in the order above | Real points |
|---|---|---|---:|
| 109 | 0, 1, 3, 7, 11 | 59, 19, 23 | 8 |
| 152 | 0, 1, 3, 7, 10 | 71, 37, 59 | 4 |
| 154 | 0, 1, 3, 7, 10 | 13, 107, 17 | 6 |
| 196 | 0, 1, 3, 7, 11 | 17, 137, 7 | 4 |

Let $L$ be the alternating cofactors of $K$ and the first rows
on $0,1,3$ over $\mathbb Q[x]/(f)$ with $y=h(x)$. They
annihilate every first row. Apply the [direct square identity](z5_quadratic.md#completing-the-direct-square)
to $K[Z(S)^2]$. Terms involving $s$ reduce to first and bare rows
because $K[Z(d)Z(S)]=4K[Z(S)]/9$ and $K[Z(d)^2]=K/6$.
The contraction against $L$ is therefore
$$
 u^2L\cdot K[Z(e_i)^2]+2uvL\cdot K[Z(e_i)Z(e_j)]
       +v^2L\cdot K[Z(e_j)^2].
$$
The [finite evaluation theorem](README.md) gives rational
coefficient vectors for both uncomputed integrals. The coordinates
of $L$ span dimension four over the rationals. Those of
$2uvL,v^2L$ span seven together. Adjoining the first, computed term
raises the dimension to eight. Adjoining instead all coordinates
of $u^2L$ raises it to nine. The computed term cannot be canceled,
so the square restores rank five in every embedding. This leaves
two other quadratic coefficient vectors unevaluated per graph.

On the seventeen earlier graphs the calculations in the first
table also supply a restoring square at each first defect, using
an exterior square at the rational point of 82. On all 21 graphs
the first defects are finite. If two distinct defects had the same
rank-four span then a common annihilator would kill the first rows
on the whole line joining them, by linearity, which is impossible.
Thus two different exceptional directions supply rank five together.
A repeated direction uses a restoring square. In all unused positions
sum currents around a site carrying nonzero charge and divide by that
charge to insert the constant one. This gives exactly the requested
ordered length, including when a single first direction already has
full rank.

## Direct weights on nineteen graphs

The [degree-26 mean theorem](direct_means.md) applies to the
[previous fifteen](unit_148.md) and these four new direct tests.
For 109 use labels $0,1,3,11,15$, for 152 and 154 use
$0,1,7,10,15$, and for 196 use $0,1,3,7,15$. The four matrix
ranks in the mean test are $4,11,21,10$ in each case.
At a fixed length $N$, insert the additional weight
$\rho^k(1-\rho)^{N-k}$ with $\rho=Z(d)$. The beta mean is
$(3+k)/(8+N)$. For each graph at most 26 values of $k$ can fail.
Thus at most $19\cdot26=494$ values can fail on at least one
of the nineteen graphs. The choice $k=3r,N=8r$ works on all
nineteen for every nonnegative integer $r$.

## Replay

Use a fresh directory. The last command by itself checks the
first-direction and square rank data from tracked files.

~~~sh
archive=$(mktemp -d)
for i in 109 154
do
    python3 -B z5_more.py "$i" --archive "$archive/htf$i" | cmp - "current_$i.json"
    for step in scalar angular
    do
        python3 -B z5_one_unit.py "$i" --archive "$archive" --worker "$step"
    done
    python3 -B z5_one_unit.py "$i" --archive "$archive" | cmp - "unit_$i.json"
done
for i in 152 196
do
    python3 -B path_few.py "$i" --archive "$archive/htf$i" | cmp - "current_$i.json"
    for step in scalar angular
    do
        python3 -B path_square.py --index "$i" --archive "$archive" --worker "$step"
    done
    python3 -B path_square.py --index "$i" --archive "$archive" | cmp - "unit_$i.json"
done
python3 -B first_last.py | cmp - first_last.json
~~~
