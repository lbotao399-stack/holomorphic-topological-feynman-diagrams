# Diagonal actions in the last two evaluation tests

Let $L$ be free Lie on ordinary letters $V$. On the [remaining positive blocks](../minimal/README.md#relation-quotients-and-remaining-tests) at twenty and twenty-one letters the map
$$
 V\otimes S_\lambda L\longrightarrow S_\lambda L,
 \qquad z\otimes P\longmapsto \operatorname{ad}_z P
$$
is injective for the following additional slot shapes. The count $q$ includes the actor $z$.

| $q$ | $\lambda$ | External types considered | Marked types tested | Pivots |
|---:|---|---:|---:|---:|
|20|$(10,4)$|57|23|2391|
|21|$(10,4)$|39|14|1937|
|21|$(14,2)$|39|13|428|
|21|$(5,5,5)$|39|direct|19|

The [earlier actions](../action/) and [two sixes](../action22/) supply the other bounds here. For the auxiliary double-octic lift, $(14,2)$ is the only two-row shape with second row less than four. The single row uses the cyclic character.

## Marked tests

Use the [marked removal argument](../action/marked/README.md#choosing-one-letter-before-taking-the-action). A kernel of external type $\rho$ injects on the coefficient of any one actor. On the remaining $q-1$ letters this projection must contain every corner deletion of $\rho$. Each such coefficient is killed by the two maps which remove a chosen slot and bracket it into each slot of the other row, summed over all choices on the removed row. Thus it suffices to find one corner deletion for which the two tests together are injective. A zero space already suffices.

On a tensor with row words $u_1,\ldots,u_a$ and $v_1,\ldots,v_b$, let $A,B$ be linear forms on the first and second rows respectively. The sum of the two removals evaluated on these forms is
$$
 \sum_{i=1}^a\sum_{j=1}^b
 (B-A)([u_i,v_j])
 \prod_{k\ne i} A(u_k)\prod_{l\ne j} B(v_l).
$$
The minus sign follows from reversing the bracket for removal on the second row. The [program](corners.cpp) evaluates words by their associative expansions. In particular $[u,v]$ is the associative expansion of $u$ acting on $v$ by successive adjoints. The leading bit in the [records](corners.txt) sets both forms to zero on singleton labels above two when it is one. Then every such singleton must be used in the selected pair. This restriction only selects fewer functionals.

Each record continues with $a+b,b,q-1$, the corner shape, multiplicity and columns. A column gives the lengths of right-nested words followed by a slash and a permutation in base 36. Label positions consecutively down Young columns starting at zero and alternate each column. Read words down the slot columns, alternate each pair and pass to symmetric rows. For a last bracket pair or a pair of singleton slots in the same Young column, sorting its labels omits a common nonzero factorial.

## Direct test

For $(5,5,5)$ there are only five types with nonzero actor multiplicities. Use the [direct action](actor.cpp) and [columns](actor.txt) in the same convention, reserving the first permuted position for the actor. Alternate triples of consecutive slots. The five determinants are differentiated by bracketing the actor into each word in turn.

The [counts](check.py) use $s_\lambda[L]$ on marked types and $p_1s_\lambda[L]$ on direct types, where $p_1$ marks the actor. Every recorded column raises the rank modulo $1009$. Run `bash replay.sh | cmp - replay.log` with Python 3 and C++17.
