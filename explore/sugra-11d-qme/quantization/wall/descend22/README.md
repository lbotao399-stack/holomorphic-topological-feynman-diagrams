# The seventeen-letter relation through total degree twenty-two

In the [order-seven model](../support/README.md) let $U$ be the image of the Lie substitutions of the seventeen-letter relation, without products by other factors. For the free Lie algebra $L$ write $S=(S_{(7,5,5)}L)_L$ for the source of these substitutions and $K$ for their kernel. At determinant order eight,
$$
 H^{22}(K,d_X+d_g)=0.
$$
Consequently the map $H^{21}(S)\to H^{21}(U)$ is onto. This reduces removal of this relation when lifting a total degree-twenty cocycle to the gauge and translation comparison for $S$. The calculation here does not require a presentation of all actual colour relations at higher lengths.

Use the projection to the $(8,4,4)$ summand. The [original calculation](../descents/README.md) identifies this projection up to a nonzero scalar, using three linear forms $A,B,C$ on $L$, as
$$
                D=\langle A,[\partial_B,\partial_C]\rangle .
$$
Thus one brackets a slot of the second row with one of the third and places the result in the first row. This map is injective through nineteen letters. For the next three lengths we need only the [two-vector](../two8.md), [one-vector and scalar](../shear8.md) supports in the table.

| Letters | Vector degree | Types | Actions on $(8,4,4)$ | Images under $D$ | Joint rank |
|---:|---:|---:|---:|---:|---:|
|20|2|68|4458|480|4938|
|21|1|24|2040|119|2159|
|22|0|15|1975|120|2095|

At length $q$ the [character check](check.py) computes the target action dimension from $p_1s_{(8,4,4)}[L]$ and the source dimension from $(1-p_1)s_{(7,5,5)}[L]$. Here $p_1$ marks a single letter. The [action theorem](../action/README.md) justifies the latter subtraction since the excess is at most five. The rank is the sum of both dimensions in every block. Thus the tested projections remain injective after the action quotient. At twenty and twenty-one letters the tested supports also include the respective one-vector and scalar supports.

These ordinary permutation splittings persist after jet substitution and integration. In the filtration by increasing gauge count $q$ the first page on total degree twenty-two is $H^{22-q}(K_q,d_X)$. At most nineteen letters $K_q$ itself vanishes. At the three larger lengths the table excludes all its possible cohomology types. This proves the stated vanishing.

Run `bash replay.sh | cmp - replay.log` with Python 3 and C++17. The [columns](columns.txt) use the [original conventions](../descents/README.md#ranks-after-substitution), including base-36 row lengths, one digit per row. The [calculation](check.cpp) expands longer brackets by
$$
 [[x,u],v]=[x,[u,v]]-[u,[x,v]].
$$
The input words have at most six letters. After a bracket they have at most seven, so four bits per letter fit in 28 bits. The simple letter weights are evaluated on the associative expansions. All recorded columns are independent modulo $1009$, hence over the rationals.
