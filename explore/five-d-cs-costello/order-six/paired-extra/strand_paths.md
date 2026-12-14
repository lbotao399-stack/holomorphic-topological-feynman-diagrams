# Forbidden cycles in the pencil of paired currents

For the [paired sixth-order detector](../paired/README.md), keep
the [strand simplices](sweep.md#simplex-decomposition) and their
[fourth moment exclusions](strand_four.md). An extra restriction
comes from **all linear combinations** of the two currents having
potentials at the same lengths. We obtain the resulting volume test
by integrating exact ratios, including possible atoms.

## Two paths force an inequality

Fix a product of simplices, with its horizontal and vertical currents.
Orient each edge as the horizontal flow and denote the two absolute
currents by $X_e,Y_e$. Both are positive in the interiors. Choose
one of the two signs of the vertical current. Call an edge common if
its chosen vertical direction agrees with the horizontal one.

Take two distinct noncommon edges $e,f$. Suppose that common directed
paths, allowed to have length zero, lead from the tail of $e$ to the
tail of $f$ and from the head of $f$ to the head of $e$. Necessarily
$$
                      X_e/X_f\ \ge\ Y_e/Y_f .
$$
Indeed, otherwise add to the horizontal flow the chosen vertical flow
times any number strictly between $X_e/Y_e$ and $X_f/Y_f$. This reverses
$e$, retains $f$, and keeps all common arcs. They give a directed closed
walk. The corresponding sum of potentials would decrease strictly around
that walk, which is impossible.

The [path routine](strand_paths.hpp) takes transitive closure of the
common arcs for the two sign choices separately. Each ordered pair
can occur for at most one sign, so $19\cdot18$ slots suffice. The tests
work also at the uncharged marked vertices, whose path sets are carried
unchanged through the vertex.

## Exact ratio distribution

In one coordinate each edge current is the sum of a subset of the seven
strand masses. For the two edges, let $a,b,c$ be the numbers of strands
using only $e$, only $f$, and both, respectively. Normalize seven
independent unit exponentials by their sum to obtain uniform masses.
The sum cancels in the ratio, leaving
$$
 R=(G_a+G_c)/(G_b+G_c)
$$
with independent sums of the indicated numbers of exponentials. A
zero subscript gives a deterministic zero. We have $a+c,b+c>0$ and
$a+b+c\le7$, giving 105 possible triples. Interchanging $a,b$ gives
the reciprocal law.

For $0<t<1$ write $F_R(t)=\Pr(R<t)$. Then
$$
 F_R(t)=\sum_{i+j<b}\binom{a+i-1}i\binom{c+j-1}j
                 \frac{t^{a+c}(1-t)^j}{(1+t)^{a+i}} ,
$$
with binomial factors of degree zero equal to one. For $b=0$ both
sides vanish. Otherwise condition on $G_a,G_c$ and use
$\Pr(G_b>z)=e^{-z}\sum_{k=0}^{b-1}z^k/k!$ at
$z=(G_a+(1-t)G_c)/t$. Expanding each power and integrating against
the two remaining gamma laws gives the formula, also when either law
is deterministic.

Let $L_R=F_R(1^-)$ and $A_R$ equal one if $a=b=0$, zero otherwise.
The only possible atom is this mass $A_R$ at one. For independent
horizontal and vertical ratios $R,S$, splitting below and above one
gives the forbidden fraction
$$
 \Pr(R<S)=\int_0^1 F_R\,dF_S+\int_0^1 F_{1/S}\,dF_{1/R}
              + L_R(1-L_S)+A_R L_{1/S}.
$$
Both integrals use only the open interval. The [driver](strand_paths.py)
expands $F_R$ into integral Laurent coefficients in $1+t$. A pair of
powers $k,l$ integrates to $l(2^{k+l}-1)/(k+l)$ when $k+l\ne0$, and
to $l\log 2$ otherwise. For each of the 11,025 pairs the program
checks the reverse probability by matching both coefficients of
$1,\log 2$ and adding the atom product. Use forty terms of
$2\operatorname{arctanh}(1/3)$ with tail at most
$9/(4\cdot81\cdot3^{81})$ for $\log 2$, taking the lower endpoint
of the resulting probability and rounding down to millionths.

## Assembly

On every cell surviving the earlier reciprocity test, retain the
**largest** excluded fraction among the previous bounds and all
the ordered path tests just described. This uses no independence
assumption between different tests. The old cell counts and fractions
are recorded separately and the driver recovers the complete
[prior receipt](strand_four.json) before using the additional gain.

Of the $190793805$ product simplices, the [new test](strand_paths.json)
improves $102641227$ individually and excludes at least
$21137742761048/10^6$ more by total volume in cell units.
Multiply each resulting assignment width by $1/720^2$ as in the
[original count](bipolar.md). Retaining the two fourth-moment shifts,
their centers and the same leading interval gives
$$
 -2895737/1000<c_2<2895736/1000,\qquad
 -338624/1000<c_4<338623/1000 .
$$
Thus the [full normalized sixth-order cubic](../paired/README.md)
and all six derivatives are strictly negative for **real ranks
$N\ge1725$**. In fact at $1725$ the scaled upper bound after dropping
the negative constant is
$$
 (2895736+338623N^2)10^{17}-11384484505617481N^4
 =-40347665250242789922265625.
$$
After division by $N^4$ the positive terms decrease. Scaling each
derivative by $N^j(6-j)!/6!$ weakens those terms and preserves the
leading term, as before. This is a sufficient rank range.

~~~sh
g++ -O3 -march=native -std=c++17 -DSTRAND_FOUR -DSTRAND_PATHS sweep.cpp -o /tmp/strand-paths
OPENBLAS_NUM_THREADS=1 python3 -B strand_paths.py /tmp/strand-paths | cmp - strand_paths.json
~~~
