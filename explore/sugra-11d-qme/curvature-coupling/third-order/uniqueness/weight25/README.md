# Fourth-order obstruction space on strict jets

For the full formal field-strength algebra $E=E(5|10)$ at unit cubic coupling, with linear subalgebra $\mathfrak h=\mathfrak{sl}_5$, the principal weight twenty-five results are
$$
 \sum_{\substack{d\ge0\\\mathrm{relative\ degrees}}}
 (-1)^d\dim H^d(E,\mathfrak h)_{25}=0,\qquad
 \dim H^{17}(E)_{25}\le4\,194\,300 .
$$
The second group contains the [strict fourth-order obstruction](../../../fourth-order/). An alternating sum of zero does not determine this group.

## Reduction to a finite Laurent complex

Use the moving-frame comparison in the second-order calculation with translations retained. Each order-$j$ planar vector contributes $5(j-1)/2$ after compensating the scale of the decomposable two-form. The planar Hamiltonian weight is therefore ten. In that weight the relative chain dimensions in degrees two through nine, followed by the ranks out of those degrees, are
$$
 (1,4,19,50,59,35,15,5),\qquad (0,1,3,16,34,25,10,5)
$$
by the [Hamiltonian calculation](../../../../further-twist/coherence/planar.md). Thus the absolute planar cohomology vanishes. The puncture is acyclic. The [compact Cartan comparison](../README.md#comparing-absolute-and-relative-complexes-at-the-origin) applies without change of the filtration bounds except for the chosen circle character. It identifies relative cohomology with that of the all-negative Laurent row shifted by ten.

The same momentum lemma there bounds ordinary relative support from below. With $w$ two-form letters, the determinant exponent needed on inputs is $(5+w)/2$ and $w$ is odd. With at most four nontranslation letters one can scale a common annihilator of their momenta. The required pole is at least $(5+w)/2>w$ for $w=1,3$. With five or more letters the depth bound leaves only the five-translation coefficient. At five letters the injection to conserving waves still holds because there is a form slot. Removing translation volume raises the required pole to $(7+w)/2>w$ for all odd $w\le5$. Hence relative degrees below eleven vanish. Scalar $\mathfrak h$ cohomology is exterior in degrees $3,5,7,9$. The only possible relative degrees at total degree seventeen are $12,14,17$, each with scalar multiplicity one.

## Laurent Euler calculation

Let $V$ be the five-dimensional character in the direction of a lower index, as in the positive-jet calculation. Use $m$ positive jets, of which $x$ are vectors and $w=m-x$ are forms. The vectors use exterior powers and the forms symmetric powers. Use $b\ge0$ for Laurent degree $-10-b$ and $s$ for translation count. Replacing $\Lambda^s V^\vee$ by $\Lambda^j V$ with $j=5-s$ on the special-linear group gives
$$
 \text{positive cost}+b+2j=25,\qquad
 d=m+5-b-j,\qquad (-1)^d=-(-1)^{m+b+j}.
$$
The Laurent character is $\operatorname{Sym}^b(\Lambda^2 V^\vee)$. With $H_l=\operatorname{Sym}^l V$, cost $i=2l-1$ gives $H_{l+1}V-H_{l+2}$ and cost $i=2l-2$ gives $H_l V^\vee-H_{l-1}$.

The [Euler replay](euler.py) adds $\Lambda^2 V^\vee$ at cost one and $V$ at cost two. For each weight monomial $z$ in the resulting characters, including multiplicity, use $(1+t^iz)^{-1}$ at odd cost and $1-t^iz$ at even cost. The desired sign requires minus the coefficient of $t^{25}$ in the product. The code multiplies the series by its logarithmic derivative times $t$. The contribution of this monomial to that derivative at $t^{ik}$ is $i(-1)^k z^k$ at odd cost and $-iz^k$ at even cost. Each Newton division is checked over the integers.

The [second replay](rows.py) keeps $m,w$ separately and uses the logarithmic derivative in the positive letter count alone. For a single positive letter at cost $i$ the term of multiplicity $k$ has weight $z^k$ with sign $(-1)^{k+1}$ for vectors and sign $+1$ for forms. Divide the convolution by $m$. Compute the remaining two characters separately. The [output](rows.log) records all $903\cdot6$ dimensions by a digest of sorted lines of integers $m,w,b$, then the six multiplicities in increasing $s$, separated by single spaces and terminated by line feeds.

Both calculations use the Weyl factor $\prod_{i\ne j}(1-z_i/z_j)$. Subtract the determinant exponent $(5+w-b)/2$ from each coordinate. The greatest possible negative exponent in magnitude is
$$
 4+x+b+(5+w-b)/2\le19
$$
since $2x+w+b\le25$. All exponents sum to zero, so the root average is exact for primes $p=23,29$. Repeated roots give zero. Divide by $p^4$ after restricting to unordered distinct quintuples of product one, using common rotation and the Weyl factorial. Residues modulo $p$ are stored as integer coefficient vectors with cyclic convolution. After summing, all nonzero residue coefficients agree by the Galois action. Subtract one such coefficient from the coefficient at zero. For the second calculation the Weyl factor already has sum zero, so this subtraction multiplies the coefficient at zero by $p/(p-1)$. The [two grids](euler.log) give Euler zero. The other weights in that output refer to the Laurent row alone.

## Stabilizer cohomology by trace removal

Use the [dual fixed-length comparison](../orbit.md). For $m\ge7$ the momentum depth gives the five-translation row. At positive $b$ the affine complex restricts isomorphically to the puncture. At the decomposable orbit let $P$ be the two-plane in the five-dimensional covector space $W$, $N=W/P$ and $U=\operatorname{Hom}(N,P)$. Let $n,r$ be planar length and planar weight. The remaining $m-n=u+c$ letters are $u$ shear and $c$ traceless normal linear fields. With residual translation exterior degree $j$ and shear cohomology degree $a$ the two weight equations give
$$
 2r+u+c+j-a=25-b,\qquad 3(r+j)+u-a=30,
$$
$$
 r=5+b-2j+c,\qquad a=u+3c-15-3j+3b.
$$
At $j>0$ the only possible planar entries by momentum depth are $n=r=0$, $j=1,2$ or $n=r=1$, $j=1$. Neither satisfies the first solved equation for $b\ge0$. Thus $j=0$ and $b\le7$ since $a\le6$. The planar character is the exterior character at $n,r$ minus that at $n,r-1$ times the doublet, plus that at $n,r-2$. The code uses Newton identities with the four quadratic fields giving $r\ge2n-4$.

For the normal calculation adjoin the trace to the linear fields. Write $L=\mathfrak{sl}(N)\oplus U$ and $T=W\otimes N^\vee$, with the shear acting on the first factor. The projection to $N$ followed by trace has kernel $L$. As modules for the Levi and shear groups, for $l\ge1$,
$$
 0\longrightarrow\operatorname{Sym}^l L
 \longrightarrow\operatorname{Sym}^l T
 \xrightarrow{\partial_{\rm tr}}\operatorname{Sym}^{l-1}T
 \longrightarrow0.
$$
The map is the derivation given by the trace on each generator. Surjectivity follows by choosing a linear element of trace one and integrating its powers.

The Cauchy decomposition for the middle term gives $S_\lambda W\otimes S_\lambda N^\vee$ for partitions of $l$ with at most three rows. Here $S_\lambda$ is the Schur functor. Pad $\lambda$ by two zeros. For each $1\le i<j\le5$ use the complementary ordered triple $k_1<k_2<k_3$. Kostant's nilradical cohomology theorem for the upper block of sizes $2,3$ gives a Levi summand in degree $a=i+j-3$. Its highest weights are the selected entries of $\lambda+(4,3,2,1,0)$, in order in each block, minus $(4,3,2,1,0)$. In particular its $SL(P)$ highest weight is $\lambda_i-\lambda_j+j-i-1$. The central $P$ weight is $u-a$, hence $u=\lambda_i+\lambda_j$. Tensoring with $S_\lambda N^\vee$ leaves one $SL(N)$ invariant exactly when
$$
 \lambda_{k_1}+3-k_1-\lambda_1
 =\lambda_{k_2}+4-k_2-\lambda_2
 =\lambda_{k_3}+5-k_3-\lambda_3 .
$$

The [replay](stabilizer.py) calls the resulting multiplicities by planar highest weight `full(u,c,a)`. For the trace-free group use the two terms of the long exact sequence, the kernel from $(u,c,a)$ to $(u,c-1,a)$ and the cokernel from $(u-1,c+1,a-1)$ to $(u-1,c,a-1)$. In every block used the corresponding pairs have disjoint highest-weight sets, checked by enumeration, except $u=0,a=6$. In this last case only the kernel occurs. The map is onto by vanishing of degree seven for the six-dimensional radical. Finally pair each resulting planar highest weight with its multiplicity in the planar character by subtracting adjacent weights two units apart. The optional comparison checks these resulting dimensions against the earlier direct shear elimination at weight fifteen.

## Bounds

At fixed $m$, let $\chi_m$ be the alternating sum of the momentum quotients, positive at $b=0$, and let $h_{m,b}$ be the stabilizer-page dimensions just computed. The actual $b=0$ quotient has dimension at most
$$
 \chi_m+\sum_{\substack{1\le b\le7\\\mathrm{Laurent\ indices}}}
       (-1)^{b+1}h_{m,b}.
$$
Indeed all later sheaf differentials increase $b$ by one. Those internal to positive $b$ cancel in the alternating sum and an incoming differential at $b=1$ only decreases the expression. On the affine row the expression using the actual positive-degree homology equals the quotient dimension by Euler characteristic.

For relative degree $d$ take $m=d-5$ in this bound. Add $h_{m+b,b}$ for $0<2b\le25-m$. No assumption on ranks between different positive lengths enters.

| $d$ | $\chi_m$ | $h_{m,1},\ldots,h_{m,7}$ | Endpoint bound | Added | Bound |
|---:|---:|---|---:|---:|---:|
| 12 | 26 | 0, 0, 1, 7, 12, 12, 3 | 23 | 21 | 44 |
| 14 | 19,168 | 2, 4, 12, 19, 4, 0, 0 | 19,163 | 27 | 19,190 |
| 17 | 4,175,053 | 11, 17, 2, 0, 0, 0, 0 | 4,175,049 | 17 | 4,175,066 |

The sum is $4\,194\,300$. The computation gives no nonzero lower bound.

```bash
python3 -B euler.py | cmp - euler.log
python3 -B stabilizer.py | cmp - <(cat rows.log stabilizer.log)
```
