# Four transverse vectors at every determinant power

[Replay](2026-12-14-higher-sphere.py) · [Exact checks](2026-12-14-higher-sphere.json) ·
[Degree one](../../explore/twistor-type-i/twistor/heat/third_sphere.md)

Take a holomorphic four-vector coefficient of the type in the
third-sphere argument, with $4+3m$ covectors, $m>0$.
Balance the four wave covectors $k_i$ and impose $v_i(k_i)=0$
on the four vectors. The alternating invariant coefficients on
this locus with **zero transverse bracket** form a one-dimensional
space at $m=1$ and the zero space at every $m>1$.

## The coefficient space

Invariant contractions reduce to four pairings and $m$ covector
determinants by canceling opposite volume tensors. Since the
covectors sum to zero, any nonzero determinant uses three distinct
wave labels and equals $\det(k_0,k_1,k_2)$ up to sign. Permuting
the four labels acts by sign on this determinant. For fixed
independent $k_0,k_1,k_2$ the four rows $(v_i(k_j))_j$ are
independent subject only to zero diagonal and zero row sums.
Each row thus has two independent entries.

On the resulting sixteen products of independent entries I imposed
the three adjacent transpositions, permuting both rows and columns.
The stacked integer matrices for symmetry and antisymmetry have
ranks 15 and 16 respectively. For even $m$ no coefficient remains.
For odd $m$ a generator is the determinant power times the symmetric
polynomial
$$
 S=\sum_{\{ij,kl\}}
 v_i(k_j)v_j(k_i)v_k(k_l)v_l(k_k),
$$
where the sum runs once over the three partitions into pairs.
Its first value on the tensor product of the row bases used in
the replay is one.

## The five-vector test

For each $0\le i<j\le4$ take the new first slot
$$
 (k_i+k_j,\ v_i(k_j)v_j-v_j(k_i)v_i),
$$
retain the remaining slots in order, and apply the sign
$(-1)^{i+j-1}$. Each merged slot is transverse. The
[receipt](2026-12-14-higher-sphere.json) gives all ten contributions
for the test with final momenta $(-1,0,1),(0,-1,-2)$,
yielding $4-2\cdot 2^m$.

For an independent polynomial test, use the first three standard
basis covectors and take
$$
 k_3=(x-1,0,-1),\qquad k_4=(-x,-1,0),\qquad
 (v_0,v_1,v_2,v_3,v_4)=(e_2,e_1,e_1,e_2,e_1-x e_2)
$$
with one-based basis vectors. Only two terms survive.

| Merged labels | Determinant | Signed pairing sum |
| --- | ---: | ---: |
| $0,2$ | $-x$ | $-2(x-1)$ |
| $2,4$ | $1$ | $-2x(x-1)$ |

The sum is $2(x-1)(x^m-x)$ for odd $m$. Thus the bracket
detects every odd $m\ge3$ and even separates their finite
linear combinations by degree.

For completeness the exceptional $m=1$ identity holds on all
five balanced transverse waves. Normalize the first three
covectors to a basis. Take the fourth arbitrary and the last by
conservation. For each of the last two covectors $(a,b,c)$
take the two vectors $(b,-a,0),(c,0,-a)$, a basis on $a\ne0$.
The replay sums the bracket as an integer polynomial on all
$2^5$ choices of transverse basis vectors and obtains zero.
Multilinearity and density prove the claim. To include rank
degeneration, approximate any balanced tuple of **nonzero** covectors
by generic balanced ones, solving one nonzero coordinate for each
vector to retain transversality. Cases with a zero covector follow
as well by perturbing such covectors in their annihilating planes
and compensating on one nonzero covector. If all are zero, the
determinants already vanish.

This calculation concerns the transverse holomorphic consistency
test. Passing to a curved heat equation still requires its
analytic and lower-degree hypotheses.

~~~sh
python3 -B 2026-12-14-higher-sphere.py | cmp - 2026-12-14-higher-sphere.json
~~~
