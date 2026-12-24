# Vanishing at ordinary degree fifteen and principal weight twenty

For the [ordinary algebra](../) $E=E(5|10)$ at unit coupling and its traceless linear subalgebra $\mathfrak h$,
$$
       H^{15}(E)_{20}=H^{15}(E,\mathfrak h)_{20}=0 .
$$
The [degree-fifteen comparison](../#the-even-character) identifies these groups with the middle cohomology of the ten-input Ward complex. In particular the two consecutive ranks in
$$
              3815\ \xrightarrow{Q}\ 20880\ \xrightarrow{Q}\ 69374
$$
add to $20880$. This is a consequence of exactness. It does not require assigning either individual rank.

## The inhomogeneous two-form-count equation

Take any relative cocycle. Use its integrated coefficient of the five translations, at form counts $w=0,2,4,6,8,10$. The form count is even by principal weight. There are $10-w$ strict vector slots and determinant order $3+w/2$. The [translation comparison](../../wall/branch.md#translation-comparison-at-fixed-count) also holds relatively since the strict truncation bound is $5(3+w/2+j)>5+5j$ at $j$ strict vector slots. Zero on restriction to the pure-vector subalgebra suffices by [injectivity](README.md#restriction-to-pure-vectors). It remains to prove this zero without an assumption on the cocycle.

Write $A_0,A_2$ for the first two components. They satisfy
$$
                 d_0 A_0=0,\qquad d_0 A_2=-d_2 A_0 .
$$
Use the [relative momentum](../slab/relative/#relative-symbols) $k$ of the two potentials, with their momenta $p_\pm=-P/2\pm k$ for total vector momentum $P$. The right side has relative degree at most one. Indeed it replaces an odd vector by the even divergence-free field $Y$ defined by $\iota_Y\Omega=F\wedge F/2$ for the prescribed volume $\Omega$. On polarizing the two forms the momentum of $Y$ is $-P$, and for the potential polarizations $u,v$ one has
$$
                p_+\wedge u\wedge p_-\wedge v=-P\wedge k\wedge u\wedge v .
$$
All derivatives on $Y$ supply powers of its total momentum.

The [strict transport formula](../slab/relative/#vector-bracket-and-the-first-drop-in-degree) preserves the filtration by relative degree at most $d$. In particular $A_2$ is a cocycle in the quotient by degree at most one. We need only the higher-degree part of the [relative calculation](../slab/relative/#ranks). To specify exactly which tests apply, here are the degrees used in descending order on eight strict vector slots.

* At ten the incoming rank is six on dimension six. At nine and eight together the rank sum is $104+1811+2823=4738$. The latter test includes the drop from nine to eight.
* At seven and six the two sums are $12174+24659=36833$ and $80918+211217=292135$.
* The [degree-five test](../slab/relative/five/#one-pairing-and-the-full-primitive) couples pairing counts within that degree. The [degree-four test](../slab/relative/four/#the-coupled-bracket) has $493363+2109417=2602780$.
* At [three](../slab/relative/three/) and [two](../slab/relative/two/normal/) the ranks of the strict bracket add to $380172+1915665=2295837$ and $359727+2612470=2972197$ respectively.

All outgoing equations used here have relative degree at least two. In particular the last test uses the bracket at degree two alone. No equation at degree one enters that rank. At every step lift the primitive by the [transverse lifts](../slab/relative/#relative-symbols) and subtract its full $d_0$ boundary. Its lower terms change the following symbols, while $d_0 A_2$ stays fixed. This proves that for a two-form-count primitive $B_2$ the difference
$$
                         A_2-d_0 B_2
$$
has relative degree at most one, still with differential $-d_2 A_0$.

## A left inverse on the pure restriction

Use the [marked-vector identification](../slab/relative/marked/#identification) in both vector degrees eight and nine. It identifies the entire relative-degree-at-most-one complex with the complex linear in a free divergence-free $Y$. In particular the previous equation exhibits the one-mark variation of $A_0$ as a boundary there. The identification is at cochain level, so closure of $A_2-d_0B_2$ is not needed.

For clarity, in ordinary cochains let $X$ be the odd vector ghost, let $L$ multiply its order-$j$ jet by $j-1$, and use the [two odd derivations](../slab/relative/marked/#the-residual-test-after-pure-vector-changes)
$$
             D X=Y,\quad D Y=0,\qquad I X=0,\quad IY=LX .
$$
For the marked Chevalley–Eilenberg differential $d$ one has
$$
 dD+Dd=dI+Id=0,\qquad DI+ID=L
$$
with $L$ acting by the same weight on all slots. Both operators preserve relative cochains since $LX$ has zero first jet. The five-translation projection intertwines $D$ up to the common orientation sign. An insertion into a translation in that coefficient would require six translations. In the ordinary pure and one-mark complexes the total weight for $L$ is ten. With $j$ positive odd slots and $m=0,1$ marks the Koszul weight $15+5(j+m)>5+5j$ gives the translation comparison in both degrees.

Let $a$ denote the ordinary pure-vector cocycle. The marked boundary therefore gives $[Da]=0$. Since $Ia=0$,
$$
                   10[a]=[IDa]=0 .
$$
This proves the required vanishing on restriction. Applying [the remaining primitive construction](README.md#restriction-to-pure-vectors) gives the assertion for the full class. The interval comparison is not needed for this implication.
