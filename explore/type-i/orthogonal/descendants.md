# The type I projection on the descendant complex

Use the [orthogonal trace and first disks](README.md) on $\mathbb C^d$ for odd $d\ge3$, with the free closed differential $t\partial_\Omega$. At level $\ell\ge0$ retain the rank-$k$ polyvectors with $k+\ell$ odd, as in [Costello–Li (76)](https://arxiv.org/pdf/1905.09269#page=32). Their form coordinates $B_{r,\ell}$ have $r=d-k$, weight $r$ and length $r-1-2\ell$. The retained diagonals have $r-\ell$ even. Every solution in the primary formal traces of [the preceding calculation](README.md) extends to these fields with its primary restriction fixed.

## Reversal of the one-disk operation

Keep the [ordered simplex formula](../README.md#arbitrary-first-disk-descendants) with $m=k+2\ell$ slots after the spectator. The coefficient on a choice of $k$ momenta is $\ell!/m!$ when the remaining consecutive blocks all have even size. Reflection preserves those choices and reverses the order of $k$ selected momenta. For a term using the closed momentum first, the choice has $k-1$ other momenta. An odd block of size $2a+1$ after $h$ selected arguments contributes
$$
                (-1)^h(a+1)\frac{\ell!}{(m+1)!}.
$$
Reflection changes $h$ to $k-1-h$. Including reversal of the $k-1$ arguments gives the same sign $(-1)^{\binom k2}$ in both terms. Transpose the $m+1$ skew matrices and reverse $m$ odd letters after the spectator. The whole sign is
$$
         (-1)^{m+1+\binom m2+\binom k2}=(-1)^{k+\ell+1}.
$$
Thus precisely the indicated parity is retained. [Direct symbol tests](disks.log) and [independent exterior signs](signcheck.log).

The [linear disk identity](../../taxonomy/10d-order-three/exchange/primary/onedisk.md#the-hamiltonian-sign) has the same ordered proof in odd dimension $d$. Merging neighbouring arguments cancels on each even block and converts the unique odd block to an even one. The sum of the new half-lengths is $\ell+1$. With $Q_0c=-c^2$ the required coefficients obey $d_{k-1,\ell+1}=-d_{k,\ell}$ for $1\le k\le d$. Both sides always lie on the same diagonal. At $k+\ell>d$ one may first specify the coefficient at rank $d$ on that diagonal. The annulus uses only level zero.

## Fixing the primary solution

The leading field variation on the retained form slots, apart from $Q_0$ on the open words, is
$$
 \begin{aligned}
       \delta B_{r,0}&=\kappa_r\operatorname{tr}((\partial c)^r)
                                   &&(r>0),\\
       Q_{\rm free}B_{r,\ell}&=-\partial B_{r-1,\ell-1}
                                   &&(r,\ell>0).
 \end{aligned}
$$
Here $\partial$ on forms is the holomorphic exterior derivative, and $\kappa_r\ne0$ is the first-disk variation coefficient. The other leading closed variations vanish. A divergence correction at level zero gives a second divergence in the sewing, hence zero. The signs follow by taking the left odd derivative in the polyvector coordinate. Both operations preserve weight and raise length by one.

Set the positive levels to zero and impose $\partial B_{r,0}=0$. This gives the primary restriction. An internal closed leg is always at level zero and lies in the divergence kernel, so restriction commutes with every contact. The free variation respects the graph identity because a flag of positive level cannot be contracted.

Allow unrestricted open jets in the following relative calculation, on both sides. At a point each dihedral trace contributes the same positive even currents as in [the primary proof](README.md#the-dihedral-trace-complex). In weight zero the cyclic complex before reflection has one generator $\operatorname{tr}(c^j)$ for each odd $j$. The sign $(-1)^{j+\binom j2}$ leaves only $j=3\bmod4$.

On the closed side fix the even integer $s=r-\ell$. Since the projection keeps this entire diagonal, on linear coefficients the free complex is the Koszul complex of the $d$ momentum components from exterior degree $d$ down to $\max(s,0)$. For $s>0$ its last quotient is the $s$th syzygy. The disk map identifies this quotient with the length-$s$ current. For $s\le0$ the only cohomology is the weight-zero constant $B_{0,-s}$. On the primary side the linear closed coefficients cancel the currents directly, leaving the single closed constant $B_{0,0}$. Tensoring and taking graded symmetric powers therefore leave cohomology only at weight zero on either side. This argument preserves the number of trace and closed factors combined.

For integration take the Koszul resolution of total momentum. Give each exterior letter weight one and subtract its exterior degree from the cochain length. Taking field cohomology first gives weights at most $d$. In the opposite order any unrestricted jet factor is free over its momentum ring. Tensoring with such a factor gives a free module over total momentum before the exact permutation projections. For primary products of constrained fields only, a sum $R$ of form degrees gives positive homology at exterior degree $i$ only at weight $i+R\le d$, by the [syzygy shifts](../../taxonomy/10d-order-three/exchange/primary/modules.md#freeness-of-the-quotient). Thus above weight $d$ the ordinary integrated quotient on each side is acyclic.

These comparisons are valid in the product over arities. At fixed number of factors use ordered factors first and fix their individual weights. In positive weight a contraction over the coefficient field on one positive-weight factor reads only one neighbouring length of that factor. Taking finite permutation projections then preserves acyclicity. The total-momentum resolution has only $d+1$ exterior degrees. In the heat equation with specified external levels the [graph bound](README.md#counting-the-unoriented-graphs) and the level-zero internal lines leave finitely many terms.

Restriction is surjective after integration by right exactness. Its kernel is acyclic above weight $d$. At order $n\ge2$ lift the specified primary interaction arbitrarily to the descendant fields. The remaining contact is closed, restricts to zero and has weight $dn>d$. Subtract a primitive in the kernel. Induction now preserves every prescribed primary coefficient, including those measured by the fivefold theta graphs.

This is the orthogonal version of the [relative lift in balanced traces](../../taxonomy/10d-order-three/exchange/primary/descendants.md). The coefficient identities on the linear disks and the kernel argument do not prescribe a particular list of unrestricted higher interaction polynomials.
