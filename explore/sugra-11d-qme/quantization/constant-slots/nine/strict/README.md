# An ordered last wave with four or five strict arguments

In the [normal point complex](../../normal/point.md) take $h=4,5$ strict arguments, $6-h$ labelled fields and highest weight $\lambda$ of total weight $s=|\lambda|$ with $9\le\lambda_1\le12$. The statements needed for [four](../four/) and [five](../five/) strict arguments are
$$
\begin{array}{c|c|l}
 h&\text{range}&\text{possible highest weights}\\\hline
 4&s\ge7&(12,-2,-3)\ \text{at seven only}\\
 5&s\ge9&(9,0,0)\ \text{at nine only}
\end{array}
$$
Each entry has multiplicity at most one. The four-strict list also vanishes below $s=4$, and the five-strict list below $s=6$.

## The five preceding arguments

Distinguish the last labelled field of Taylor order $m$. A preceding type $\mu$ at weight $S=|\mu|$ contributes with the multiplicity of $\lambda$ in $\mu\otimes L_m^*$ for $m=s+1-S\ge0$. Here $L_m$ consists of divergence-free fields of order $m$. As in the [three-strict calculation](../three/), the other terms of the differential increase $S$. Pieri gives $\mu_1\le13$.

With four strict arguments the preceding test has one labelled argument. For first parts through eight use the [249 direct quotients](low.log) from the four-argument list of [five.py](../../normal/five.py). At first part nine use [the cup calculation](../one.md), and at ten through thirteen use [the previous highest tests](../../normal/five.md). For five strict arguments the preceding test has no labelled fields. Through weight eight and first part nine the [94 direct tests](low.log) follow from Euler marking by the strict degree-four list. At weight nine and above, the marked degree-four tests with one labelled field keep only orders at least two on that field. Indeed the quotient cutoff is at most the total weight minus one, and the top cup tests retain this property. They detect the strictly marked complex as well. Thus the vanishing there excludes the unlabelled strict degree-five cohomology by Euler marking. Use the same prior calculation for first parts ten through thirteen.

Write $u$ for an upper bound on the preceding multiplicity. The [adjacent ranks](adj45.log) use the full preceding complex at every possibly nonzero $u$. The [replay](preceding.py) checks the middle dimension and both rank bounds there. The totals are
$$
\begin{array}{c|r|rrrrr|r}
 h&\text{preceding types}&S=4&5&6&7&8&\text{resulting types }\lambda\\\hline
4&49&8&56&19&2&1&379\\
5&46&0&0&3&45&19&418
\end{array}
$$
The entries at each $S$ are sums of upper bounds. No equality of the two adjacent modular ranks with their rational values is required.

## Counting incoming and outgoing ranks separately

Work through $S=9$ or the last allowed weight $s+1$, whichever is smaller. One may subsequently increase the cutoff. The omitted preceding cohomologies in degrees through $h$ vanish. Thus full cohomology injects into the quotient at degree $h$ and agrees in lower degrees. For the full complex in the given range of first parts, degrees below $h-1$ vanish by the smaller input lists. At $h-1$ use the [preceding five-input results](../one.md) and [first parts ten through thirteen](../../normal/five.md). The possible multiplicities are two at $(9,-2,-3)$ for $h=4$, and one each at $(9,0,-4),(10,-2,-3),(11,-2,-3),(12,-2,-3)$ for $h=5$.
Call this upper bound $b_\lambda$.

For cochains $C^j$ of one fixed $\lambda$ in the quotient, exactness below $h-1$ gives
$$
  \operatorname{rank} d^{h-1}\ \ge\
     \sum_{\substack{0\le j<h\\\text{cochain degrees}}}
        (-1)^{h-1-j}\dim C^j-b_\lambda .
$$
On the preceding block $\mu$ write $A$ for that alternating sum computed *before* tensoring with the last argument, $d$ for the dimension in degree $h$, $y$ for a measured lower bound on its outgoing rank. The contribution to the dimension left after the alternating sum and the preserving outgoing pivots is at most $d-y-A$. Starting with $u$ columns, therefore subtract
$$
                        A-d+y+u.                              \tag{1}
$$
Multiply by the Pieri multiplicity, sum over preceding types and subtract $b_\lambda$ from this correction once. The entries of (1) can have either sign. For $S\le5$ in degree four and $S\le7$ in degree five, [the input table](prev.log) includes even the zero-$u$ blocks in (1). The Taylor character bounds each weight coordinate below by $-5$, and the total below by $h-5$ for any cochain contributing to the alternating sum or middle degree. The table covers this range through first part thirteen.

For larger $S$ the preceding groups below $h$ vanish by the [four-input lists](../../normal/five.py), so the preceding incoming rank is exactly $A$. For an untouched block use the characteristic-zero inequality $d-\operatorname{rank}d^h-A\le u$ and omit the correction. For a block used in elimination the measured preserving incoming and outgoing ranks already sum to $d-u$, which gives $d-y-A\le u$. These same inequalities apply above the original cutoff. The [total corrections](preceding.log) are $2238,2311$.

The [elimination](transfer.py) uses the [ordered-wave intertwiners](../three/transfer/pieri.py) and [preserving pivots](../three/transfer/work.py). It measures additional **outgoing** rank. Keep the old trial columns corrected by solving all selected preserving pivot rows in increasing $S$. At each level adjoining any further independent residual rows proves that many additional pivots on the whole differential. This follows by adjoining the preserving diagonal minors to the residual minor, before reduction modulo $1009$. The trial columns need only be cochains giving the measured rank. They need not lift individually to rational cohomology. On blocks untouched by a trial, the diagonal rank can be used directly. Equivalently, order the blocks by $S$, eliminate the selected pivot rows on the trials, and adjoin disjoint diagonal minors. A block whose preserving columns are omitted but whose rows are used is included in the measured blocks. For clarity, the [support check](certify.py) starts at every possible new type and closes under all products with the strict field of order $1+S-S'$ from each earlier level $S'$. Keep every type that can pair with the last wave to give the tested $\lambda$ and satisfies the necessary cochain weight bounds. Every such preceding block in the tested range is present, including on the three-strict run. Thus the unused diagonal blocks cannot be reached from the trials even in characteristic zero. They supply a separate triangular minor. The remaining correction (1) is independent of these trial choices.

## The two upper levels in degree four

The [transfer](4.log) has the following counts before and after the residual equations, with the incoming correction still to be subtracted.
$$
\begin{array}{c|rr}
 S&\text{before}&\text{after}\\\hline
 4&1688&1688\\
 5&10509&10433\\
 6&11881&7977\\
 7&8076&2368
\end{array}
$$
At $S=7$ take the pure new columns with all earlier trials zero. They already obey every equation through seven. The [next action](top.log) has rank $95$ on these $99$ columns. At $S=8$ add the twelve possible new columns. Their first action at $S=9$ has rank twelve using just the preceding target $(5,3,1)$ with dimension $7514$, incoming rank $1428$ and outgoing rank $6086$. The last columns give zero on the weight-eight residual rows, so both rank gains can be used. The resulting sum of upper bounds is
$$
                  2368-2238+12-95-12=35 .
$$
It splits as $5,16,13,1$ at $s=4,5,6,7$, with the last copy at $(12,-2,-3)$.

## The last wave in degree five

The [same calculation](5.log) gives
$$
\begin{array}{c|rr}
 S&\text{before}&\text{after}\\\hline
 6&348&348\\
 7&7945&7945\\
 8&10196&9384\\
 9&9384&2427
\end{array}
$$
The difference $2427-2311=116$ splits as $2,27,25,11,44,5,2$ at $s=6,\ldots,12$. For $s\ge9$ this leaves 62 directions in 35 types. At each such type take any slice of the current trial columns of dimension equal to the corrected bound. The subsequent rank on that slice is again a lower bound on the additional outgoing rank. It need not be a complement to the incoming image. There are no more preceding middle cohomology columns. At $S=10$ the rank is $59$ and the remaining types are $(9,0,0),(11,1,-1),(12,0,-1)$. The first has no further levels. At $S=11$ the other two give rank two. The final [quadratic cup](../five/#the-last-type-at-weight-nine) tests the first type in the actual frozen-wave problem.

## Replay

Use Python 3.11 or later with NumPy, python-flint and a C++20 compiler. The first command checks the saved dimension and rank accounting for each type independently. The rest recompute the matrices. Run in this directory.

~~~sh
set -o pipefail
python3 -IB certify.py | diff - check.log
python3 -Bu preceding.py all | diff - preceding.log
python3 -Bu transfer.py top | diff - top.log
python3 -Bu transfer.py 4 | diff - 4.log
python3 -Bu transfer.py 5 | diff - 5.log
~~~
