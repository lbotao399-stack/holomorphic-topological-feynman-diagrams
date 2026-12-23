# The five slots $11222$ at length seven

Use the [remaining list](one-more.md) and its notation. The profile with two quartics, three quintics and two quadratic excesses can also be removed. This leaves $1233,11123$ at leading length seven. In the following $E_i=Z_{0,i+1}$ and $T_i=Y_{0,i}$ for costs $i=1,2$. The additional cost-two field is $Z_{1,0}$.

## The tangent linear map

There are no two fields in the smooth or nodal fibres and no four fields on the two curves. At the tangent centre take the linear part in the nine normal and mixed variables, all of which occur independently in both $E_i$ columns. The column $Z_{1,0}$ has zero linear part by [the quintic formula](one-block.md#column-splitting). With five fields the $E_1$ column removes all parameters and the bare $z$ weight is five. With four fields and $Z_{1,0}$ absent, the same column removes all parameters, since both zero-power letters at cost two are already present. The remaining ordinary quintic has $W\le4$ and the fields have $W=-2$ in total, whereas the required $W$ is at least ten.

Suppose now that $Z_{1,0}$ is present. Remove its letter from the notation. There are two slots each of costs one and two, with three of the four fields $E_1,T_1,E_2,T_2$ present. The minimum parameter degree is two, since the bare $z$ weight, including $Z_{1,0}$ and the one remaining ordinary test, is at most seven. If the ordinary test is outside the three active rows $j=1,2,3$, it has zero linear variation and the fully occupied other cost removes every parameter. Keep only the nine active tests at each cost.

Write $x_1,\ldots,x_9$ for the parameters in rows $(L,P,J),(A,B,C),(a_0,b_0,c_0)$. The row entries in the three positions of row $j$ are the corresponding parameters times
$$
        3-j+(i+1)(1+j/3),\quad
        3-j+(i+1)(1/2+j/3),\quad
        3-j+(i+1)j/3
$$
for $E_i$, while $T_i$ has row $0,-2j x_{3j-2},(4j-3)x_{3j-1}$. For the active linear map in parameter degree $m$ take a coordinate for each missing field and each of the nine ordinary tests, choosing signs so that the outgoing map multiplies by that field entry. This map is onto the full polynomial degree $m+1$ because the $E_i$ columns contain all variables.

For two different missing fields $r,s$ and ordinary tests $F,G$ in their slots, the incoming relation is
$$
               r(F)e_s(G)-s(G)e_r(F),
$$
where $e_s$ denotes the missing-$s$ term. At equal cost add the expression with $F,G$ interchanged. In degree two multiply these columns by all nine parameters. The [two-prime replay](one-five-slots.py) gives rank
$$
                    1455=36\binom{10}{8}-\binom{11}{8}
$$
for both primes. Thus the entire outgoing kernel is hit in this degree. The kernel of a row of linear forms spanning all variables is generated in degrees zero and one: split the constant dependencies and use the polynomial Koszul relations. It follows that every larger degree is hit as well.

This conclusion passes to the translation quotient. A lifted cycle has outgoing image $B g$, where $B=N\cdot r+2M\cdot t$ is the translation relation. The polynomial degree of $g$ in the nine parameters is $m$, so outgoing surjectivity in degree $m-1$ allows subtraction of a multiple of $B$ from the lift. All steps respect the two weights. This proves the required four-field vanishing for the linear map. Removing lowest terms then gives the full assertion by the finite parameter filtration at fixed weights.

## Two ordinary tests on the curves

At either curve three fields are necessary in the last-pole calculation. They consist of $Z_{1,0}$ and the two zero-power fields of costs one and two, reparametrizations at the cusp and currents at the transverse conic. There remain a quartic and a quintic. At the cusp the two zero-power fields detect the eight variables transverse to the point on the curve, including both mixed groups. At the transverse line they detect the six nonneutral and transverse entries, with the other two neutral entries detected by $Z_{1,0}$. Use [the first variations on the curves](one-quintic.md). Since every available field is already present, the incoming relations at each cost can be taken separately. In degree two of the scalar slots at a cost these are the symmetric relations from the repeated tests.

At the transverse line an ordinary quintic assigned to a neutral entry leaves the other cost-two column available to remove every nonneutral factor. Two neutral factors vanish by the symmetric relations and the active quintic itself has $z$ weight at most one. Thus the total is at most $2+3+1+2=8$. With any other ordinary quintic the neutral variables are removed individually. At the cusp any further linear relations from $Z_{1,0}$ can only reduce the answer. For an upper bound, then, use two ordinary tests on the same set of variables $x_i$, one test $u_i$ of cost one and one $v_i$ of cost two. The two sets of relations are
$$
                x_i u_j+x_j u_i=0,\qquad x_i v_j+x_j v_i=0 .
$$
A spectator in either place kills all these parameters. Without a mixed factor the bare maximum is $2+3+4=9$. With a factor, the relations kill quadratic products and make $x_i u_j v_k$ alternating in the three indices. The $z$ weight is $5+h_i+h_j+h_k$ where $h_i$ is zero on a normal direction, one on a quadratic mixed direction and two on a linear mixed direction. Thus at $h=10$ the indices are one quadratic and two distinct linear directions. At $h=11$ three distinct linear directions are required, possible only at the cusp. The translation relation may impose further equations.

These spanning terms of the linear calculation have regular cycle lifts. In either cost consider the two-column cycles on a single ordinary test used in [the quartic calculation](one-marker.md#the-extra-transverse-test). At cost two the $E_2$ entries in row one are $6L,9P/2,3J$ and the $T_2$ entries agree with the cost-one table. Wedge the cost-two cycle with the $Z_{1,0}$ dual, so that its additional column gives no further condition. The product with a cost-one cycle and the extra parameter is a three-field cycle in the given symmetric powers.

* At the cusp choose the two tests on distinct linear directions. Each has a lift $F E_i^*+G T_i^*$ with $E_i(G)=T_i(F)$, as in [the cusp calculation](one-quintic.md#cusp-values). The specialized matrix is triangular with diagonal one on the linear tests. The off-diagonal steps replace $u$ by $v$ or $v$ by $w$, with coefficient proportional to $s^{-1}$. The test correction for $w$ vanishes at the cusp centre. The mixed parameter may be chosen independently. Order the two tests by their assigned directions and use the alternating quotient. The triangular corrections there retain the leading coefficient, and every nonzero term still has distinct linear labels. The largest bare $W$ is $4+4+3-4=7$ for the two tests, mixed parameter and vertical dual together. At $h=11$ it is $4+3+2-4=5$. Thus the required powers of the cusp parameter $s$ are at least three. They can be realized by $a_0,b_0,c_0$ with a factor of $a_0$ or $b_0$: every integer at least three is $3+2l$ or $4+2l$ for $l\ge0$. This gives zero transverse leading value. In fact the extra factor vanishes to positive transverse order, and the mixed coefficient already contributes one factor, so the entire class is zero there by the quadratic-product bound.
* On the transverse line use $F T_i^*+G E_i^*$ with $T_i(G)=E_i(F)$ for the first two positions of row one. This is possible by the displayed two columns and the quartic table. Their values at the transverse centre on the two currents are the given two tests, since the currents have no $z$ component. These two tests correspond to the two different nonneutral linear directions over the field of $c_0$. Use $A$ or $B$ as the remaining parameter. The bare $W$ values are $4,5$, including the current and vertical duals. Any required Laurent coefficient is therefore a **nonnegative** power of $c_0$, since $10\le W\le14$ and $c_0$ has weight two. Remove any cusp component by the preceding independent lifts.

In this argument the first nonzero filtration can have only one parameter factor, both on the cusp and on the transverse line. The constructed lifts span that quotient and there is no higher associated grade. Thus $H^1_{\mathfrak m}(M^3)$ already vanishes in the indicated weights before taking the frame cokernel.

## Smooth term

The only generic field is $Y_1$ with remaining ordinary costs $1122$. Apply [the active-pair calculation](one-more.md#smooth-terms), now with two quartics in place of a spectator of cost four. Their combined maximum $z$ weight is still six. With two active tests both mixed factors are required and one minor has both indices of weight two. With one active test only the weight-zero test paired with a weight-one mixed factor requires the exceptional spectator marking: then all other tests have maximum weights, and one can mark a quartic while retaining the active minor. In every other active case mark the active test of weight one after the possible index exchange. For the passive terms one of the two quartics has weight at least two, since the full allowed deficit is at most three. Mark it as before.

The marks of cost three have weight at most two, and the active mark of cost four has weight zero. They cannot remain in a projected target of this profile or any earlier excluded length-seven row by the [weight bounds](one-repeat.md#smooth-marked-terms). Conversely the earlier marks are absent in the current ordinary costs. The same two successive incoming maps on top local cohomology give the asserted exclusion.

Run `python3 -IB one-five-slots.py | cmp - one-five-slots.log` to check the two linear ranks and the minimum exponents of the regular lifts.
