# Alternating transverse arguments in the two planar layers

At weight sixty and ordinary degree eleven the [two remaining Witt layers](plane-witt.md) have upper bounds
$$
                  m=3:\ 61,\qquad m=4:\ 481 .
$$
Hence the quadratics-relative planar cohomology has dimension at most $542$. The bounds allow cancellation between and within the layers. We keep alternation in the $m$ arguments of $q$-degree at least two when separating the positions.

## The symmetric moment quotient

Use the [moment replacement](plane-witt.md#the-preserving-differential) with $s$ extra horizontal arguments, so $e=\deg_u=30+s$. The ordinary alternating condition on the ordered transverse arguments becomes **invariance** on the Čech complex of the moment ring
$$
 R_m=\mathbb C[x_i,u_i:1\le i\le m]/
          \left(\sum_{i=1}^m u_i x_i^j:0\le j<m\right).
$$
Indeed permuting the $x$ variables on the all-negative row includes the sign of the Čech orientation. The remainder basis and the additional ideal $P(t)\mathbb C[t]$ are fixed under this permutation. One may take invariants after each equivariant filtration, by averaging. On a piece supported on a partition of the indices the independent positions give the local cohomology for that support, with the natural induced action. In particular permutations within a block contribute no extra orientation sign once the positions coincide.

Separate the center $\sum_i x_i/m$, a polynomial variable by translation of the moment equations. At centered position degree $d$ and degree $e$ in the $u_i$, the invariant dimension is
$$
 H_m(d,e)=[X^dY^e]\,\frac1{m!}\sum_{\sigma\in S_m}
 \frac{(1-X)\prod_{j=0}^{m-1}(1-X^jY)}
 {\prod_{\ell\ \mathrm{cycle\ lengths\ of}\ \sigma}
       (1-X^\ell)(1-Y^\ell)} .                                  \tag{1}
$$
The denominator is the trace on the two polynomial rings. The regular moment sequence consists of invariants, and $1-X$ removes the center.

Filter by vanishing on partitions with successively fewer distinct positions. At distinct block centers the moment equations separate into the moment equations in each block. In fact polynomial remainders at the blocks split by the Chinese remainder theorem when the cross differences are invertible. A single index has $u_i=0$, and a pair has $u_1=-u_2$ and equal positions at its generic point. The support consists precisely of the partitions with $\sum_{i\in B}u_i=0$ in every block $B$. This follows by interpolation at distinct centers. Each such component has dimension $m$, and the complete intersection has no embedded primes. Thus the kernel of restriction to the generic local rings at all partitions except the full collision is supported on that collision. The all-singleton component has no positive $u$ degree. Below we give the entire successive images at the other partitions. Polynomial representatives are specified for a chosen labeling and averaged over all labelings, dividing out the nonzero multiplicity.

## Images with at least two positions

At $m=3$ use the pair with one singleton. Only even $e$ contributes by exchange within the pair. Every polynomial of the two positions occurs with the unique pair monomial of that degree. One may use $u_1u_2$ times a power of $u_1-u_2$ to select the pair $1,2$. At $m=4$ the first piece has one pair and two singletons. The same argument gives the whole polynomial ring symmetric in the two singleton positions at even $e$. At centered degree $d$ its dimension is $\lfloor d/2\rfloor+1$.

At $m=4$ next restrict the kernel of this first piece to the partition into a triple and a singleton. The singleton has $u_4=0$. At generic $u_1+u_2+u_3=0$ the triple has a first-order direction. With center $x$ its positions are
$$
 (x_1,x_2,x_3)=(x,x,x)+\epsilon
             (u_2-u_3,u_3-u_1,u_1-u_2),\qquad \epsilon^2=0 .
$$
Indeed the centered linear moment leaves this line, and its quadratic moment is $-9u_1u_2u_3\epsilon^2$. The formula includes the whole generic local ring. Filter the image by the power of $\epsilon$.

The value coefficient is symmetric of degree $e$ in the three $u_i$. The first-order coefficient is alternating of degree $e+1$ because permutations act on $\epsilon$ by their sign. Both vanish when any $u_i$ of the triple is zero. For the first-order coefficient, at $u_3=0$ the two first positions move together, so the derivative is taken inside the preceding pair locus. Consequently both coefficients are divisible by $u_1u_2u_3$. The alternating one also contains the Vandermonde. Writing
$$
       N(j)=\#\{(a,b)\in\mathbb Z_{\ge0}^2:2a+3b=j\},
$$
the two multiplicities are $N(e-3)$ and $N(e-5)$, with the second beginning at position degree one.

All these coefficients occur with arbitrary polynomials of the two centers. For the value coefficient use the required symmetric polynomial on the triple. Its triple product factor removes all other singleton choices and kills the preceding locus. To obtain a first-order coefficient, divide it by the triple product. The result is a sum of the displayed three differences times polynomials in the $u_i$, since those differences generate the positive-degree ideal on the trace-zero plane. Replace each difference by the corresponding $x_i-x$, then multiply by the triple product. The value is zero and the first-order coefficient is as prescribed. Averaging preserves this coefficient by its permutation law.

The remaining two-pair restriction has $u$ values $(a,-a,b,-b)$. Each pair exponent is positive and even, since at a zero pair one is in the first locus. For each unordered pair of distinct such exponents summing to $e$ there is one unrestricted polynomial of the two positions. Equal exponents require a symmetric polynomial. To see surjectivity, factor out $\prod_i u_i$ to kill both preceding loci. The symmetric polynomials in $a^2,b^2$ are restrictions of symmetric polynomials in the four $u_i$. The alternating part in $a^2,b^2$ is divisible by $a^2-b^2$ and needs one antisymmetric position factor. The polynomial $\sum_i(x_i-\sum_j x_j/4)u_i^2$ restricts to that product of differences. The common position and the square of the position difference also lift by symmetric polynomials in the four positions. This realizes all pair-exchange invariants. Thus at even $e$ the centered multiplicity at degree $d$ is
$$
                   \left\lfloor\frac{e-2}{4}\right\rfloor+
                       \mathbf1_{4\mid e,\ 2\mid d}.
$$

## The full collision and the Witt ranks

Subtract the preceding dimensions from (1). The result is the multiplicity of the component supported on the full collision in centered degree $d$. Only $0\le d\le(m-1)(m-2)/2$ is needed. Indeed in the ordered [position filtration](plane-witt.md#separating-the-positions) a class supported at the centered origin has zero image on every polynomial piece with more than one position, by torsion freeness in the remaining relative coordinate. On one-position pieces the multiplier has degree at most $\sum_{j=2}^m(j-2)$. This argument also bounds the invariant subspace. For example at $e=30$ the multiplicities at $m=3$ are $5,4$ and at $m=4$ they are $14,26,33,12$.

Take the Čech complexes and the remaining Witt differential on these successive images. A block of size $n$, with total $u$ degree $v$ and centered position degree $d$ internal to the block, has coefficient
$$
                  a=2n+v+d-\binom n2
$$
in (4) of [the Witt calculation](plane-witt.md#separating-the-positions). Use the filtration by internal centered degree. The action on a difference of positions in the block gives $f'$ times that difference to first order. The $u$ terms give $v f'$ and the internal pairs subtract $\binom n2 f'$. This also proves the formula for the first-order direction of the triple. The coefficient between blocks of sizes $n,n'$ is $nn'$, and that between the block and any of the $s$ additional positions is $n$. When two singletons or two equal-exponent pairs can still be exchanged, we use the whole position module for an upper bound, since the required invariant piece is a direct summand.

With $b$ independent block positions and $r=b+s$, the same positive Witt test uses degree $10-m-r$. The [ranks](plane-witt-blocks.log), after restoring the multiplicities, give
$$
\begin{array}{c|rrrrrrr|r}
 r&1&2&3&4&5&6&7&\text{total}\\\hline
 m=3&0&0&0&19&20&16&6&61\\
 m=4&12&121&196&133&19&0&0&481
\end{array}
$$
Run `python3 -IB plane-witt-blocks.py | cmp - plane-witt-blocks.log` with the [preceding evaluator](plane-witt.cpp).
