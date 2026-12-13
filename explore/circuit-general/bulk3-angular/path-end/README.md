# The remaining V8_1 path at graph 163

Every trivalent vertex of [graph 163](../../fiveloop/enum_d3.json) touches a source chain. The unmarked star route therefore has no first move. In the original unit source frame the bare value is

$$
\begin{aligned}
 &-\frac{374694051909895187}{2956679911342080000}
 +\frac{69815730245179}{63371911680000}\zeta(3)
 +\frac{4013066616397}{4073908608000}\zeta(5)\\
 &\qquad+\frac{4325911}{99018612000}\zeta(3)^2
 -\frac{37647607}{17107200}\zeta(7).
\end{aligned}
$$

The calculation below converts the entire sum to one-loop triangles and three-link ladders by rational identities on functions of a single endpoint. The exceptional unit connecting power requires three extra divergence identities. The proof applies to this bare scalar record. It does not assert that arbitrary higher current moments admit the same reduction.

## Dual path with two fixed hubs

Start from the signed [series and complementary-edge calculation](../path_bare.py), with [route](../routes.json) at 163. There are 610,680 nonzero terms with common denominator 259,200. The dual Schwinger powers $\alpha$ sum to $56$ at $q=8$. The position powers $p=8-\alpha$ sum to $40$. Order the edges as
$$
 01,02,03,12,13,14,23,24,25,34,35,45.
$$
Pin vertices 2 and 3 at 0 and a unit vector $e$. The other vertices make the path $0,1,4,5$. Denote the positions of 1 and 4 by $x,y$ and the power on 14 by $h$. Throughout, each integrated point $x$ has measure $d^{16}x/\pi^8$. Use $A=|x|^2$ and $B=|x-e|^2$.

For the left endpoint take the tuple $(u,v,w,a,b)$ of powers on $02,03,01,12,13$. For the right endpoint use $25,35,45,24,34$. In each tuple the first three powers define a [one-loop triangle](../../three-stars/star.py). The endpoint function is
$$
 L(x)=A^{-a}B^{-b}\int\frac{d^{16}t}{\pi^8}
    |t|^{-2u}|t-e|^{-2v}|t-x|^{-2w}.
$$
Use $R(y)$ for the right endpoint. The pair contributes the integral of $L(x)|x-y|^{-2h}R(y)$. Its position conversion factor is $\prod_j\Gamma(p_j)/\Gamma(8)$, including the power on the fixed edge 23. The program retains the full numerator of this factor on the original term **before** any identity below. The divisor $\Gamma(8)$ cancels against the angular measure at the end.

### Permutations and convergence

One can permute the hubs $0,e,\infty$ simultaneously in the two functions. Complete each tuple by the following two triples, keeping $w$ fixed,
$$
 (u,v,16-u-v-w),\qquad (a,b,16-h-a-b-w).
$$
Reflection about the midpoint interchanges the first two entries of each triple. Inversion at zero interchanges the first and third. Indeed for inversion $X'=X/|X|^2$ the distance squared becomes $|X-Y|^2/(|X|^2|Y|^2)$ and the volume factor is $|X|^{-32}$. Applying this substitution to every integrated point proves the stated transformation, including the contribution of $h$ at each endpoint. These operations have unit scalar prefactor. We also allow an endpoint $A^{-a}B^{-b}$ with no triangle, encoded by $u=v=w=0$. Then only its second triple matters.

Write $u_i,a_i$ for the entries of the two triples. The local order at the corresponding hub after moving it to zero is
$$
 s_i=a_i+\max(0,u_i+w-8).
$$
For a triangle this uses $1\le u_i,w\le7$. When $|x|=r$ is small, the ball $|t|<2r$ contributes at most a constant times $r^{16-2u_i-2w}$. The annulus $2r<|t|<1/2$ gives the same bound or a bounded term, with a logarithm at equality. Outside, the remaining integrability follows from the two other triangle exponents. Thus $|L(x)|$ is bounded by a constant times $r^{-2s_i}(1+|\log r|)$. With no triangle take $s_i=a_i$.

Strict convergence of the pair follows if at each hub
$$
 s_i(L)\le7,\qquad s_i(R)\le7,\qquad s_i(L)+s_i(R)+h\le15.
$$
On comparable shells for $x,y$ the diagonal is integrable because $h<8$, and the sum inequality gives a strictly positive radial margin. At disparate radii first use the single-endpoint bound on the smaller shell. At infinity use inversion. Hence all later termwise integrations are justified whenever these three tests hold. For a fixed right endpoint the three allowable upper bounds on the left are $\min(7,15-h-s_i(R))$. The program sorts these bounds by permuting the hubs. If a block is handled by the uniform bounds $(7,7,7)$ at $h=2$ after a divergence step, admissibility is checked for the resulting right endpoints as well.

## Pointwise endpoint identities

At each power $h$ and sorted bound triple, construct a list of simpler left endpoints.

* For a triangle keep the first completed triple strictly between zero and eight. In the second triple require three nonnegative entries with at least one zero. The tuple must satisfy all its local bounds.
* Include pure monomials with the same local bounds. Their completed powers sum to $16-h$ and each is at most seven. At least two are positive.

For a triangle in this list one can place a zero in the second slot of its second triple and a positive power in the first. This leaves a single hub power beside the triangle. After integrating $x$ against $|x-y|^{-2h}$ this is exactly a [three-link ladder](../../zigzag-angular/spectrum.md). For a pure monomial, place two positive powers at the finite hubs. Integrating $x$ then gives a triangle.

The [program](endpoint.py) compares functions before the $x$ integral. In the notation of the one-loop evaluator put
$$
 D=(1-A-B)^2-4AB,\qquad U=\log A,\qquad V=\log B,
$$
and let $T$ be its unit four-dimensional triangle. Multiplying each endpoint by $D^6$ gives a Laurent polynomial in $A,B$ with coefficients in the linear span of $1,U,V,T$. Equality is checked by comparing **formal coefficients**. This requires no assumption of independence among functions. Nonzero minors modulo $1{,}000{,}003$ select columns and rows. Rational elimination on that minor is followed by multiplication back into the complete Laurent matrix over $\mathbb Q$. Thus the prime serves only to choose a convenient minor.

### The unit connecting power

At $h=1$ the 228 selected ordinary columns are supplemented by three functions. Put $E$ equal to the endpoint with tuple $(1,1,7,1,6)$ or $(1,1,7,2,5)$. Use the two columns
$$
 (x\cdot\nabla_x+15)E
 =\big(2A\partial_A+(A+B-1)\partial_B+15\big)E
$$
and the reflection of the first under $A\leftrightarrow B$. The script computes these exactly by the triangle derivatives and verifies cancellation of any extra factor of $D$ in the denominator.

For a fixed $y$ away from the hubs, integrate the divergence of $x E(x)|x-y|^{-2}$. The endpoint orders for these two tuples are respectively $(1,6,7)$ and $(2,5,7)$. At the unit hub the flux is bounded by a constant times $r^{15-12}(1+|\log r|)$ or better. At zero the vector contributes another factor of $r$. At $x=y$ the flux is of order at most $r^{13}$. At infinity inversion gives $|E(x)|\le C |x|^{-16}(1+\log |x|)$ and the flux tends to zero. Since
$$
 x\cdot\nabla_x |x-y|^{-2}
 =-|x-y|^{-2}-(|x|^2-|y|^2)|x-y|^{-4},
$$
the resulting identity is
$$
 \int (x\cdot\nabla_x+15)E(x)|x-y|^{-2}
 =\int E(x)(|x|^2-|y|^2)|x-y|^{-4},
$$
with the same measure in $x$ on both sides. For the reflected column reflect the right endpoint too. The two terms on the right each lower one direct power by one and now have $h=2$. The script verifies the convergence tests for every such pair, so the cutoff identity can be integrated against the right endpoint. These contributions are included before solving the $h=2$ block.

The [certificate](certificate.json) records all fifteen systems. Targets are counted within each block and can recur at different bounds.

| $h$ | Blocks | Left targets | Right endpoints | Selected columns per block | Rational coefficient comparisons |
|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 241 | 241 | 231 | 187,980 |
| 2 | 1 | 493 | 837 | 267 | 420,036 |
| 3 | 2 | 1,340 | 648 | 261–298 | 1,182,769 |
| 4 | 4 | 2,529 | 722 | 252–324 | 2,286,530 |
| 5 | 7 | 4,054 | 612 | 210–345 | 3,719,788 |

The comparison count is the number of entries in the full target matrices. Entries with zero coefficient are included.

## Angular normalization and evaluation

After the simultaneous hub permutations the left triangle has $b=0$. The ladder has path powers $v,w,h$ from the unit point to $y$ and radial powers $u,a$. The additional factor is
$$
 \prod_{j\in\{v,w,h\}}\frac{\Gamma(8-j)}{\Gamma(j)},
$$
taking all three occurrences even if some powers agree. A pure monomial gives the triangle with powers $a,b,h$ with no additional factor. Both use the same normalized position measure. The two endpoint factors are each put over $A^7B^7(z-\bar z)^{13}$, with $A=|y|^2$ and $B=|y-e|^2$ at this stage. The angular measure supplies
$$
 -\frac{\Gamma(8)}{14!}(z-\bar z)^{14}\frac{d^2z}{\pi}.
$$
Consequently the combined denominator prior to simplification is $A^{14}B^{14}(z-\bar z)^{12}$, and the overall factor after the position conversion is $-1/(259200\cdot14!)$.

The standard selection yields 213,341 terms after collecting identical oriented endpoint pairs. They group into 128 triangle and 322 ladder sums and give 14,447 plane rows. The [complex boundary calculation](../../zigzag-angular/integration.md) gives the value above. The [real Euler replay](euler.py) uses the [calibrated equations](../../zigzag-angular/ladder_regulator.md) instead. For each Laurent coefficient it reconstructs the entire equation from the unreduced reference rows. The [witnesses](euler.json) include the exact coefficients of those identities.

## Reproduction

The first command is run from `bulk3-angular`. It reconstructs the signed input directly and writes the complex-boundary answer with the intermediate archives. The later commands use either that scalar archive or its standalone record with the same powers and denominator. The program sorts terms before computing the scalar digest.

```sh
python3 -B path_bare.py /tmp/htf-v81 163
cd path-end
python3 -B endpoint.py /tmp/htf-v81/163.scalar.json --plane /tmp/ordinary.json | cmp - certificate.json
python3 -B endpoint.py /tmp/htf-v81/163.scalar.json --reverse --plane /tmp/reverse.json | cmp - reversed.json
python3 -B euler.py /tmp/ordinary.json /tmp/reverse.json | cmp - euler.json
```

The [second calculation](reversed.json) reverses the entire list of rational and single-hub candidates before choosing minors. It uses 255,160 endpoint pairs and 403 groups of ladder terms. The different 15,048-row plane is integrated on its own. The replay requires Python, python-flint and the dependencies of the existing angular evaluator.
