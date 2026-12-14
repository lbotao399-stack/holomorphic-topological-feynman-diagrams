# Two original dipole readings can preserve all moments through order three

Use one unit dipole supported on a segment of a chain with a
bivalent internal vertex. Orient the chain along the dipole.
Write $x$ for the dipole's response on its own segment, $y$ for
its response on a different segment measured in the reverse
orientation. Then $y=1-x$ pointwise by conservation. Both are
ordinary original-edge readings. Write $K[W]$ for the signed
integral with an extra ordered product of currents $W$ at the
fixed preparation. The product may involve any edges and
directions. The empty product is included.

On the five-loop bulk3 graphs of the [chain theorem](chain_omissions.md)
we obtain the following equalities.

| Maximum length of $W$ | Inserted polynomial $P$ with $K[WP]=K[W]$ |
|---:|---|
| 1 | $286 x^3 y^5$ |
| 2 | $\frac{220}{21} x y^3+\frac{11}{3}x^4$ |
| 3 | $\frac{143}{9} x y^5+\frac{143}{3} x^4 y^2$ |

For example on graph 82 use source $9\to10$, label 15 for $x$
and label 13 for $y$ (the oriented edge $7\to10$).
For the [squared reading on label 1](../../../notes/reviews/2026-12-13-z5-square.md)
the last row computes an exact combination of **two length-eight
integrals** from the single square. The same two extra words
work simultaneously on every other second or third response,
including sources unrelated to $9\to10$. On graph 298 the
corresponding labels are 15 and 14 for source $10\to11$.

## Reduction to integer nodes

Assume absolute convergence as in the chain theorem. With the
exterior fixed, the omission coordinate of the dipole segment is
$y$. Its complement $x$ has the beta law with parameters 3 and 5.
Conditional on $x$, the other omission weights divided by $x$ have
an independent Dirichlet law. Every response is affine in $x$
at fixed ratios, so averaging a product of length $r$ leaves a
polynomial of degree at most $r$. The result is valid also for
a signed exterior integral. Thus preservation of all ordinary
beta moments of degrees $0,\ldots,r$ suffices. It is necessary
when the bare period is nonzero, by testing the original products
$1,x,\ldots,x^r$.

Fix a length $N>0$ and combine $x^i y^{N-i}$ with positive
rational coefficients $c_i$ on the chosen nodes $0\le i\le N$,
zero elsewhere. With $(a)_j=a(a+1)\cdots(a+j-1)$, set
$$
 m_i=\frac{(3)_i(5)_{N-i}}{(8)_N},\qquad
 w_i=c_i m_i,\qquad p_i=\binom Ni m_i.
$$
The $p_i$ sum to one by $x+y=1$. For the $j$th moment, after
multiplication by $(8+N)_j$, the required equation is
$$
     \sum_i w_i(3+i)_j=\sum_i p_i(3+i)_j.
$$
These are monic polynomials in $i$ of successive degrees.
Consequently the problem is exactly positive integration on
the integers $0,\ldots,N$ for the beta-binomial probabilities
$p_i$, through degree $r$.

For a random integer $I$ with these probabilities, the expectation
of its $j$th falling factorial is the falling factorial of $N$
times $(3)_j/(8)_j$, by selecting $j$ distinguished success positions
in the binomial expansion. Substitution for $j=1,2,3$ gives
$$
 \mu=\mathbb E I=3N/8,\qquad
 V=\mathbb E (I-\mu)^2=5N(N+8)/192,\qquad
 \mathbb E (I-\mu)^3/V=(N+4)/20.
$$

A single positive word works through order one precisely when
$8\mid N$, with $i=3N/8$ and $c_i=1/m_i$. No single word of
positive length preserves order two. For two nodes $u<v$,
the weights are necessarily
$$
          w_u=\frac{v-\mu}{v-u},\qquad
          w_v=\frac{\mu-u}{v-u}.
$$
They work through order two precisely when
$(\mu-u)(v-\mu)=V$, which forces both weights positive.
This is equivalent to $3(3N-8u)(8v-3N)=5N(N+8)$.
For $N>1$ the first solution has $N=4$ and $(u,v)=(1,4)$.

## All two-word rules through order three

Under the second-order equality, the third centered moment divided
by $V$ for these two atoms is $u+v-2\mu$. Matching it yields
$$
    u+v=\frac{4N+1}{5},\qquad uv=\frac{2N(N-1)}{15}.
$$
Thus $N=5k-4$ with $k\ge1$, and the difference $d=v-u$ satisfies
$$
 8k^2-3d^2=5,\qquad
 (u,v)=\left(\frac{4k-3-d}2,\frac{4k-3+d}2\right).
$$
Conversely $d$ is odd. These are integers in $[0,N]$ since
$d\le4k-3$ and $d\le6k-5$, directly by squaring for $k\ge1$.
They satisfy both moment equations.

All positive solutions are generated from $(1,1)$ or $(2,3)$
by iterating
$$
               (k,d)\longmapsto(5k+3d,8k+5d).
$$
The transformation preserves the quadratic form and has determinant
one. There is no solution at $k=3$. For $k\ge4$ its inverse gives
$(5k-3d,5d-8k)$, both positive with first coordinate strictly
smaller, since $8k/5<d<5k/3$. This proves completeness by descent.
The lengths through 100 are $1,6,36,91$, with nodes $(0,1)$,
$(1,4)$, $(8,21)$ and $(21,52)$. Length one is the pointwise
identity. No two words at $N>1$ preserve order four since the test
polynomial $(I-u)^2(I-v)^2$ has strictly positive expectation
under the full probabilities but vanishes on the two nodes.

[The replay](dipole_words.py) checks every ordinary moment directly
through the first failed order, all two-node solutions through
length 100 and both recursive branches against the exact equations.
[Receipt](dipole_words.json)

~~~sh
python3 -B dipole_words.py | cmp - dipole_words.json
~~~
