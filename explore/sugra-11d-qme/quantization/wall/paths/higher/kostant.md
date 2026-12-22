# A rectangular nilradical for the open-path complex

Let $K$ be the [orthogonal trace kernel](../README.md). Work in the quotient by all closed traces at the point. For the [endpoint reduction](../endpoint.md), $E$ is the space of five first-jet directions and $H$ the three traceless colour directions, with its given trace pairing. Divide out the top product of the fifteen even-head singletons, retaining $m$ exterior omissions $\chi$ in $E^\vee\otimes H$. The remaining polynomial variables are the skew doubleton $D$, of degree $d$, and the mixed columns $2s,U$. Count any other labelled exterior words, including spectator tensors, by their lengths in the list $L$ and write $T$ for their total length.

We give a necessary highest weight test for the diagonal cohomology with $m\le6$. In the degree-twenty-five problem it excludes every no-cycle term for the two-vector insertion, and leaves a short list for one vector and for an additional two-form. It does not require any rank bound on physical field strengths.

## The exterior quotient

Use the [polynomial lift](low.md#lifting-to-three-auxiliary-variables). The three exterior relations are $l_v=\langle\chi^i,(2s_i+\operatorname{ad}U_i)v\rangle$, for $v\in H$ and the spatial index $i$ contracted. In the polynomial lift the three auxiliary variables $z$ are commuting, with
$$
                   d z_v=l_v,\qquad d U_j=\chi^i D_{ij}.
$$
Here $d$ acting on variables denotes the differential. The other generators are closed. This computes the diagonal cohomology through exterior degree six. Indeed at positive auxiliary degree the relation differential alone is exact through exterior degree seven. On the locus of independence it is a polynomial de Rham resolution. The omitted set has [codimension at least eight](../twenty.md#a-polynomial-lift-of-the-one-hole-equation). For a cycle of exterior degree $j$ the local primitives can be glued by descending through $j-1$ further steps, using the vanishing of structure-sheaf cohomology through degree $j-1\le6$. The same descent in degrees at most six detects polynomial classes in the exterior quotient on this open. This justifies both the leading relation comparison of the [mark filtration](../endpoint.md#filtration-by-the-other-paths) and the successive lifting through the outgoing equation at $m+1$. There are finitely many lift steps because auxiliary degree $k$ leaves mixed degree $5n-2d+m-T-2k$, with $n$ the required determinant power after the top product.

## Two independent copies of the last three variables

Set $V=E\oplus H$ and use the abelian algebra $\operatorname{Hom}(H,E)$ of strictly upper rectangular matrices. Start with its full coefficient module
$$
                         \operatorname{Sym}(\Lambda^2 V\oplus V).
$$
In the exterior square the three blocks are $D,U,\Lambda^2 H$. In $V$ they are $2s,H$. In an orthonormal basis of the trace pairing write $U_j^\alpha$ for the generator $f_\alpha\wedge e_j$, using basis labels $f_\alpha$ of $H$ and $e_j$ of $E$. Then the Chevalley–Eilenberg differential replaces each $f_\alpha$ by $\chi^{i\alpha} e_i$, fixing $e_i$. Thus it has the prescribed action on $U$. The image of $f_\alpha\wedge f_\beta$ is
$$
                  -\chi^{i\alpha}U_i^\beta+\chi^{i\beta}U_i^\alpha .
$$
The map from the last exterior block onto $\langle\chi^i,[U_i,v]\rangle$ as $v$ varies is an isomorphism by the three-dimensional alternating bracket tensor. In the vector block the image of the last three variables is $\langle\chi^i,2s_i v\rangle$. Their prescribed sums give exactly $d z_v$. This identifies the polynomial lift with the subalgebra using only these three sums in the two last blocks.

Resolve this subalgebra by differentiation in the three complementary directions, keeping the sums fixed. These derivatives commute with every rectangular matrix action, since all action coefficients are independent of the last blocks. The resolution is the ordinary polynomial de Rham resolution in the complementary directions. Denote its exterior degree by $j=0,1,2,3$. Its exterior factor carries no spatial weight. The sum of symmetric degree in the full coefficient module and $j$ is fixed. At $z$-degree $k$ in the original lift the sum is
$$
                      (d+k)+(5n-2d+m-T-2k)+k=5n-T+m-d.
$$
Both differentials preserve this sum and the spatial weight. Taking instead the rectangular cohomology first gives an upper bound on the desired cohomology.

## The finite test

Let $\alpha$ be a spatial highest weight before adding the words of $L$. Tensoring their exterior powers by Pieri gives shapes $\mu$. Thus $\alpha=(n-\mu_5,\ldots,n-\mu_1)$ is necessary for the determinant. At complementary degree $j$ the rectangular cohomological degree is $m-j$. For a partition $\lambda$ on $V$ occurring in the coefficient module one has
$$
                \lambda_1+\lambda_3+\lambda_5+\lambda_7
                       =5n-T+m-d-j .
$$
Indeed the symmetric algebra of $\Lambda^2 V$ has the paired-row partitions, with symmetric degree half their size. Tensoring with a symmetric power of $V$ adds a horizontal strip. The even rows of the result are exactly the old paired lengths, so the first, third, fifth and seventh rows count the full symmetric degree.

Apply [Kostant's nilradical cohomology theorem](https://doi.org/10.2307/1970237) to the rectangular parabolic in $\mathfrak{gl}(V)$. The centre just records the total weight. A shuffle choosing rows $1\le i_1<\cdots<i_5\le8$ for $E$ has the following length and shifted spatial part:
$$
              \sum_{\substack{1\le r\le5\\\text{spatial rows}}}(i_r-r)=m-j,
              \qquad \alpha_r=\lambda_{i_r}+r-i_r .
$$
These follow by shuffling $\lambda+(7,6,\ldots,0)$ and subtracting $(7,6,\ldots,0)$. We need no multiplicity assertion for the cohomology after the complementary derivatives. If no partition satisfies the two tests at any $j$, the diagonal cohomology is zero.

## Application at determinant order ten

Let $q$ count gauge degree in the point cohomology. For a required determinant power $N$ after including the top product put $n=N-3$. Enumerate the [endpoint exact sequences](../endpoint.md) at excess $\ell\ge17$ with $e=q-\ell$ extra letters. A path of length $k\ge2$ costs $k-1$, and has charge $1,0,-1$ for two even ends, mixed ends or two odd ends. Count as $d$ the length-two charge-one paths. If there are $b$ odd-odd singletons $\Theta$, exterior symmetry makes them a single word of length $b$ for $b>0$. The count $m$ is fifteen plus the sum of nonsingleton charges minus $b+\ell$. Thus $m\le q-19$. The [frame weight](../frame.md#the-four-independent-columns) requires $d$ plus the number of words in $L$ to be at least $n$.

The [enumeration](profiles.py) uses the [low-degree tests](low.md) at $m=0,1$ and the rectangular test at $2\le m\le6$. Every row in the following table with a surviving type has $\ell=17$ and no additional marks besides $\Theta^b$ and the displayed spectator. The column $\alpha$ is taken before adding either.
$$
\begin{array}{c|c|c|ccc|l}
 q&N&\text{spectator lengths}&b&m&d&\alpha\\ \hline
 23&12&(3,4,1^j),\ 0\le j\le2&-&-&-&\text{none}\\
 23&10&(2)&2&2&6&(7,6,6,6,6)\\
 24&11&(3)&0&5&7&(8,8,7,7,7)\\
 24&11&(3)&2&3&7&(7,7,7,7,7),\ (8,7,7,7,6)\\
 24&11&(3)&3&2&7&(7,7,7,7,6),\ (8,7,7,6,6)
\end{array}
$$
The third row vanishes also by the [five-omission argument](../skew4/#the-exceptional-exterior-degree-five). In the second row the spectator and $\Theta^2$ together contribute the exterior fourth power. Use the frame test at $(n,m,d,L)=(7,2,6,(4))$. Its slack is zero. The only colours are invariant, since $\Theta$ is a scalar. Adjoining the raising operator on weight zero to the differential and stabilizer equations gives rank $1620$ on $1620$ columns. Thus this row vanishes as well. The [mixed joining](coupled.md) resolves the last two rows.

The [receipt](profiles.log) also lists the scalar candidates and checks the low-degree inequalities on the indicated profiles at determinant orders nine and eleven. At eleven the rectangular calculation here does not test omissions seven or eight. Run
~~~sh
python3 -IB profiles.py | cmp - profiles.log
~~~

Run the invariant [exterior-four calculation](four.py) at both primes with
~~~sh
python3 -IB four.py | cmp - four.log
~~~
