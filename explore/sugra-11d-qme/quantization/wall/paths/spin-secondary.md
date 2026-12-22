# The second family in the Clifford kernel

This is the quotient of the [kernel resolution](spin-kernel.md#resolving-the-covariants) by the first family. The required gauge degree is $19-h$. Write $r=2m$ and denote the transposed generator shape by
$$
        \lambda_r^\top=(18+a,18+b,2+r,2^b,1^{a-b}),
                \qquad t=a+b,\quad a\ge b\ge0 .
$$
The resolution degree for the kernel is $2+t$. The effective gauge degree is $17+m+e+q_c$, so $m\le2$ is necessary. We first justify the nonzero edge scalars used by the joining test.

## Linear maps between the generators

For $r=0$ these are the scalar Józefiak–Pragacz–Weyman covers with two-row parameter $(1+a,1+b)$, retaining both rows nonempty. Their nonvanishing is the [scalar cover result](determinant.md#which-joining-map-is-tested). Wedging $r$ fresh labels gives a natural module map from the scalar orthogonal covariants tensored by $\Lambda^r U$ to the degree-$r$ covariants. We show that on the indicated generators in $\operatorname{Tor}$ it is nonzero at every $a,b$. This supplies naturality for all the other covers.

### The unique Koszul summand

Use the Gram Koszul model of [Sam, Snowden and Weyman, (4.2) and Theorem 4.4](https://arxiv.org/abs/1209.3509). Here $U$ is the auxiliary label space, $V$ the orthogonal space of dimension sixteen, and $k=3+t$ the resolution degree for the actual covariants. In the $\lambda_r$ part of the Koszul complex the degree-$k$ term before taking orthogonal multiplicities is
$$
             \Lambda^k(\operatorname{Sym}^2 U)
                         \otimes\operatorname{Sym}^{32+r}(U\otimes V).
$$
Let $\sigma$ be a shape in the first factor and $\theta$ a Cauchy shape in the second. The Frobenius rule for the first factor has arm length one more than leg length at every diagonal box. In particular $\sigma^\top_1+\sigma^\top_2\le k+1$. For diagonal rank at least two, equality requires rank exactly two, since each further diagonal hook costs at least one more pair. Rank one has $\sigma^\top_2=1$, excluded by $\lambda^\top_{r,2}\le\theta^\top_1+\sigma^\top_2$ and $\theta^\top_1\le16$.

The first two columns of $\lambda_r$ have total length $36+t=32+k+1$. By the two-column tensor product bound equality is required in both contributions. Thus $\theta^\top_1=\theta^\top_2=16$. For $\Lambda^r V$ to occur the remaining shape must be a single column of length $r$. Indeed deleting the two full columns removes a determinant square on $V$, trivial on the orthogonal group. Among degree-$r$ Schur modules only $\Lambda^r V$ can contain that orthogonal type, by the metric pairing theorem and alternation. The first- and second-column bounds then give $\sigma^\top_1\ge2+a,\ \sigma^\top_2\ge2+b$. Consequently
$$
           \theta_r^\top=(16,16,r),\qquad
           \sigma^\top=(2+a,2+b,2^{b+1},1^{a-b}).
$$
The skew shape $\lambda_r^\top/\sigma^\top$ has row lengths $16,16,r$. Its Littlewood–Richardson filling of content $(16,16,r)$ is unique, the three rows filled respectively with $1,2,3$. Thus there is exactly one such copy in the chain group. The modification rule gives one copy in homology, so the full copy consists of cycles and none are boundaries.

### Wedging on homology

The Koszul map multiplies the polynomial coefficient by the universal exterior $r$-fold minor. On the Cauchy component $\theta_0$ its projection to $\theta_r$ is nonzero by multiplying the square of the sixteen-rowed determinant by a highest $r$-rowed minor on the same labels. This is the unique Pieri map there. We must also check that coupling first to $\lambda_0$ gives a nonzero map onto $\lambda_r$.

Transpose all permutation representations by the sign. Consider the skew seminormal representation of $\lambda_r^\top/\sigma^\top$ on the remaining $32+r$ labels, and take the standard tableau filled consecutively by rows. Its seminormal basis vector generates that entire skew representation. Indeed an adjacent transposition at two incomparable boxes connects the swapped tableau with nonzero coefficient by the seminormal formula. Successive such swaps connect all linear extensions of the box order. Thus the projection of this vector onto the isotype $(16,16,r)$ is nonzero.

The vector is invariant under permutations within the consecutive row blocks of sizes $16,16,r$, and lies in the branch with shape $\lambda_0^\top$ at the end of the first 32 labels. The isotypic projector commutes with these block permutations. In its image the type on those first 32 labels must be $(16,16)$. Indeed two consecutive horizontal strips of size sixteen require a first row of at least sixteen and at most two rows, and the final shape has first row sixteen. Project the original vector to that $(16,16)$ type on the first 32 labels. This leaves its final nonzero projection unchanged, and keeps the $\lambda_0^\top$ branch since the first 32 labels act within it. These are precisely the two coupled Pieri lines in question, by restriction of permutation tensors to the three successive groups of labels. Their pairing is nonzero. Undoing the transposition proves the claim for the Koszul map and hence for $\operatorname{Tor}$.

Lift the module map to the minimal resolutions. Its constant terms on generators are these maps on $\operatorname{Tor}$. Comparing the parts linear in Gram entries of the commuting square with the resolution differential uses only the constant terms since all differentials are minimal. At a fixed level a scalar second-family shape can reach only its corresponding $\lambda_r$ under the vertical $r$-strip before transposition. The first two transposed rows already have fixed sum, so both must be unchanged. A scalar first-family source at that level has first transposed row $19+t$, too long for the second family. For $r>0$ it also cannot reach the first family by the constant term since that target is smaller. Thus at each second-family cover the scalar arrow followed by wedging must equal wedging followed by the new arrow. The former is nonzero. Tested on all fresh alternating labels, the wedge map is injective on the irreducible target of the scalar cover by equivariance. This proves nonvanishing of every needed cover.

## The surviving distribution

Use two ordinary even heads, a third even label denoted $3$, and two odd tails. Require maximal weight on the ordinary heads, then on the third label among the remaining labels. Equivalently kill the replacements of $3$ or a tail by an ordinary head and the replacements of a tail by $3$. This is the [highest comparison](determinant.md#the-two-colour-spaces), applied to the two successive blocks. On shapes in question the ordinary head type is $(\det U_2)^{18} S_{(a,b)}U_2$, the third label occurs $2+2m$ times and the tail type is $S_{(a,b)}W_2$. Here $U_2,W_2$ denote the two-dimensional label spaces. Identifying $W_2=U_2^*$ and imposing diagonal weight $(\det U_2)^{18}$ picks one copy of every desired type by the identity endomorphism. Conversely these highest conditions and counts select only the displayed family.

The ordinary head count exceeds the tail count by thirty-six. At most $2+2m$ units can be supplied by paths joining an ordinary head to the third label. Thus at least $17-m$ ordinary head pairs are needed. At most fifteen of them can be singletons. Consequently
$$
                       2-m\le e=2-m-h-q_c .
$$
Equality forces $h=q_c=0$. Every third label must pair with an ordinary head. There are fifteen saturated ordinary singletons, $2-m$ commuting ordinary doubletons $D$, $2+2m$ odd singletons $Y$ with one ordinary head and one third label, and $t$ commuting mixed ordinary-head and tail singletons $B$. All other distributions are impossible.

The saturated product $\Xi$ contributes $(\det E)^3$. The remaining polynomial in $Y,D,B,\zeta$ has spatial determinant power five. Set the four $B$ columns and $\zeta$ in order to the standard frame in five directions numbered $0,\ldots,4$. This restriction is injective by the dense orbit of independent columns. Direction four occurs at most twice in $Y$ and at most $2-m$ times in the doubletons. Thus $1+m\le l\le5$, $m-l$ odd, and $t=19-l$ by spatial degree.

## The projected joining test

Use the diagonal mixed cap removing an ordinary head and a tail, followed by highest projection, retaining the distribution with one more ordinary doubleton and one missing ordinary singleton. The map is a rank lower bound by the [forest of two-row covers](determinant.md#which-joining-map-is-tested) and the nonzero arrows above. In detail, at a pair of levels $t,t-1$ the source index $b$ is adjacent only to $b,b-1$ in the target. Thus nonzero edge scalars can all be absorbed in independent source and target rescalings. Zero test scalars can only lower the rank.

In the one-hole coefficient write $\chi_{\alpha\delta}^i$ for the derivative of $\Xi$ in the ordinary singleton $X_{\alpha\delta,i}$, multiplied by two on the diagonal, with $\alpha,\delta$ the ordinary basis labels $0,1$. This scaling includes both orientations on an equal symmetric pair. Write $B_{\nu\rho,j}$ for column $(\nu,\rho)$ in direction $j$, and $Y_{\nu,i}$ for a third-label singleton. The coefficient of the cap on $\Xi F$ is, up to a common scalar,
$$
 \sum_{\substack{\alpha,\delta,\nu\in\{0,1\}\\\mathrm{endpoint\ labels}}}
      \chi_{\alpha\delta}^i\,\epsilon_{\delta\nu} D_{ij}
                     \frac{\partial F}{\partial B_{\nu\alpha,j}},
                 \qquad \epsilon_{01}=1,\quad\epsilon_{10}=-1 .
$$
Here $\epsilon$ is alternating and the spatial directions pair with the hole and derivative. Indeed the removed head $\alpha$ of $X$ pairs with tail $\alpha$ of $B$, and the remaining heads give the skew pair $\delta,\nu$. This uses the [mixed cap orientation](nineteen.md#the-projected-cap).

If the projected cap vanishes, this coefficient belongs to the span of the ordinary-head lowerings. To see why the lowering from the third label to a tail adds no correction, first project orthogonally off the images of all ordinary-head lowerings. That subspace and its orthogonal complement are stable under both tail-to-third and third-to-tail operators by the matrix-unit relations. The unprojected cap is killed by the tail-to-third operators. They preserve the contraction since replacing a tail by the third label never produces a contracted ordinary head or tail. Hence the first projection is already highest in the remaining labels. This proves the assertion.

Only lowering an ordinary singleton can contribute to the selected one-hole coefficient. Lowering any other path cannot supply an ordinary doubleton, remove a third label or remove a tail. In particular lowering on a $Y$ or $B$ gives an unwanted pair. The correction space is therefore bounded by the span of
$$
    \sum_{\substack{\delta\in\{0,1\}\\\mathrm{head\ labels}}}
             \chi_{\alpha\delta}^i B_{\delta\rho,i},
       \qquad
    \sum_{\substack{\delta\in\{0,1\}\\\mathrm{head\ labels}}}
             \chi_{\alpha\delta}^i Y_{\delta,i},
$$
times arbitrary coefficients of the other variables. This upper bound on corrections suffices.

### Frame ranks

On the frame, column $(\nu,\rho)$ points in direction $i=2\nu+\rho$. A derivative with respect to entry $j$ of this column acts by $5\delta_{ij}-E^{\rm rest}_{ij}$, where the matrix unit replaces direction $j$ by $i$ on $Y,D$. This follows from the [infinitesimal frame identity](determinant.md#restriction-to-a-frame). The fifth column $\zeta$ has no component at $i<4$. Use this derivative both for the two off-diagonal diagonal-group equations and for raising a tail to the third label, which differentiates $B_{\nu\rho,j}$ and multiplies on the left by $Y_{\nu,j}$.

The first four correction relations eliminate $\chi_{\alpha 0}^{\rho}$ in favor of $-\chi_{\alpha 1}^{2+\rho}$. After this substitution the second set of corrections at $L=2+2m$ copies of $Y$ has $2\binom{10}{L-1}$ columns. Their ranks at $L=2,4,6$ are $20,240,504$, respectively, over both test fields. These are full column ranks, so reducing the cap by these pivots is valid in characteristic zero as well. The $D$ variables simply tensor the correction space with the required symmetric power.

The [replay](spin-secondary.py) stacks the diagonal and raising conditions with this reduced cap. Its [receipt](spin-secondary.log) at both primes gives

| $m$ | $l$ | Frame coefficients | Rank before cap | Rank with cap |
|---:|---:|---:|---:|---:|
| 0 | 1 | 10 | 10 | 10 |
| 0 | 3 | 685 | 683 | 685 |
| 0 | 5 | 588 | 585 | 588 |
| 1 | 2 | 112 | 111 | 112 |
| 1 | 4 | 952 | 945 | 952 |
| 2 | 3 | 70 | 68 | 70 |
| 2 | 5 | 28 | 26 | 28 |

Every surviving coefficient is detected. There are no other source distributions at this degree. This proves the vanishing in the quotient by the first family used in the [lifting argument](spin-kernel.md#separating-the-first-family).
