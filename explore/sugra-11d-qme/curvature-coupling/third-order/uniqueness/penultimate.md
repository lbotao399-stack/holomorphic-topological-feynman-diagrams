# Vanishing in relative degree nineteen at weight fifteen

Work in the [three translation rows](README.md#the-three-translation-rows-on-laurent-coefficients),
with translation count $s$, coefficient index $b$ and row degree
$r$ before the shift by ten. The cohomology after the positive-jet
differential vanishes at $(s,r)=(4,4)$ and $(5,9)$. Consequently
$$
 H^{19}(E(5|10),\mathfrak{sl}_5)_{15}=0 .
$$
In fact the relative cohomology at this weight is supported in
degrees thirteen through eighteen. For the graph degree fifteen
this removes another potential source of higher differentials.

## The three consecutive spaces

At four translations the penultimate degree forces $11+b$ positive
jets with budget $12-b$. At five translations the numbers are $14+b$
and $15-b$. Both force $b=0$, with one cost-two vector jet $X_2$
and the other slots cost-one form jets $F_1$. Select just the part
of the previous degree with $b=0$ and two $X_2$ slots. The next
degree has only $F_1$ slots. The [character calculation](bounds.json)
and [outgoing ranks](top.md) give the following dimensions.

| $s$ | Selected source | Whole middle | Whole target | Incoming minor size | Residue modulo 104729 |
|---:|---:|---:|---:|---:|---:|
| 4 | 773 | 219 | 21 | 198 | 2519 |
| 5 | 1297 | 240 | 20 | 220 | 103694 |

In each row the outgoing map is onto. Thus it suffices to prove
that the indicated incoming minor is nonzero. This proves equality
of image and kernel even for the restricted source.

Write $F_a=\partial_a F(0)$ and $Y^i_{ab}=\partial_a\partial_b X^i(0)$.
By the [highest-row calculation](top.md) the vector argument in the
differential is replaced by
$$
 A^i_{ab}=(*(F_a\wedge F_b))^i .
$$
No coefficient of $F_0$ survives on this row at $b=0$. The action
on $F_1$ cannot produce two positive letters of total cost one.
The vector jets are odd. For a contraction with the vector slots
ordered first and second, the value on one remaining vector $Y$
is therefore the value at $(A,Y)$ minus the value at $(Y,A)$, up
to one overall sign. Repeated evaluation of the even $F_1$ requires
no division. The bracket is trace-free by
$\sum_a dz^a\wedge F_a=0$.

## Reading the square minors

[Five volumes](minor5.txt) and [seven volumes](minor7.txt) each list
the evaluation points first, followed by contraction words. Use indices
zero through four. Each point starts with a mark, $u,v,w$ and a
count. The mark selects a basis vector for the coefficient in row
four and is ignored in row five. Give $Y^u_{vw}$ and $Y^u_{wv}$
value one, counting a repeated position only once, with other entries
zero. The condition $u\notin\{v,w\}$ gives zero trace. Each of the
remaining quadruples $j,a,b,x$ adds $x\,dz^a\wedge dz^b$ to $F_j$.
The [replay](penultimate.py) verifies the closure relation exactly.

Read each word in triples, two vector slots with output first, then
form slots with derivative first. For $e$ volumes the labels zero
through $e-1$ each occur five times and contract the corresponding
indices in reading order against an alternating volume. The labels
$e,e+1$ connect the two upper vector indices to lower indices. In row
four the single remaining label $e+2$ uses the mark. These are genuine
special-linear invariants. This argument uses neither a spanning
assumption on the chosen contractions nor genericity of the points.

The [integer evaluation](penultimate.cpp) sums over skew indices of
each two-form in the contraction. When both hit one volume, the two
orientations contribute equally. A new volume entry contributes the
parity of the number of larger earlier entries and repeated entries
vanish. The wedge in $A$ uses ordered pairs only. The resulting
matrix has contractions as rows and points as columns. Its determinant
is a minor of the composite of the source selection, differential
and evaluation map. Both [residues](penultimate.json) are nonzero,
so the characteristic-zero ranks are at least the listed sizes.
The [independent check](../../../../../notes/reviews/2026-12-13-penultimate.md)
gives the six dimensions, verifies every input and recomputes 34
entries with unbounded integers.

The only possible row at shifted degree nineteen was $s=5,r=9$.
The row with three translations is acyclic, and the four-translation
row now stops at $r=3$. In particular any higher differential
raising total degree into $s=5,r=5$ would require a class in a lower
translation row of shifted degree fourteen, which is absent. The
five-translation row has no higher translation row to hit. Thus at
degree fifteen the positive-jet cohomology on that row already gives
the answer. The remaining dimension there is still undetermined.

~~~sh
g++ -std=c++17 -O3 -ftrapv penultimate.cpp -o /tmp/penultimate
python3 -B penultimate.py /tmp/penultimate | cmp - penultimate.json
~~~
