# The original cube graph 307

The zero-based [census index](../fiveloop/enum_d3.json) is 307, with the
four bivalent sources on $2,8,9,4$ and $3,10,11,5$ in path order. Put
arbitrary three-component sources at 8, 9, 10, 11 whose sum is zero, with
all trivalent injections zero. In the kernel convention the exact bare
value is
$$
\begin{aligned}
 K_{307}(\lambda;0)
  ={}&\det(\lambda_8,\lambda_9,\lambda_{10})^5
  \left(\frac{209691158759}{3422083230720000}
    +\frac{1112805271}{11882233440000}\zeta(3)\right.\\
    &\left.\hspace{20mm}
    +\frac{10273}{916839000}\zeta(3)^2
    -\frac{86417}{471517200}\zeta(5)\right).
\end{aligned}
$$

The [full tensor](direct_307.json) gives all 16 oriented edges in original
order. The three columns of `first_current_coefficients` multiply
$\lambda_8^a,\lambda_9^a,\lambda_{10}^a$, respectively, with the same
determinant power outside their sum. This is the positive moment of the
original current with free index $a$. A displacement derivative at zero
changes the sign. The dictionary keys `1`, `z3`, `z3*z3`, `z5` denote the
four displayed constants. No weight-seven term survives. These identities
hold also for singular sources by [polynomiality](README.md).

## Evaluation

[direct.py](direct.py) uses the [sparse linear minor](../bulk3-star/minor.py)
for the original polynomial. The two point checks in the receipt compare
it to the original grounded Laplacian. The complete
[series integrals](../five-loop-completion/chain_currents.py) retain
the particular current and the loop adjugate correction before
integrating any resistance share. Eliminate unsourced stars at 0 and 6.
The two private sides joining 2 to 3 are parallel and give one beta
factor. After their merger the six-vertex terminal is dual to V7_2.
Use the [slot map](routes.json) and replace each terminal Schwinger
power by $q$ minus that power on the target. The
[two-path integration](../zigzag-angular/paired.py) includes the
full position normalization. The
[plane integral](../zigzag-angular/integrate_z5.py) leaves no diagonal
term. The receipt records the complete simple-pole and boundary sums
and digests of the intermediate coefficient lists.

| Positive input | Level | Series terms | Terminal scalar terms | Plane terms |
|---|---:|---:|---:|---:|
| Bare | 8 | 3,933 | 3,328 | 9,967 |
| Edge $10\to11$, source 9 | 9 | 217,136 | 128,422 | 15,410 |
| Edge $10\to11$, source 10 | 9 | 273,838 | 148,106 | 14,945 |

The [source and symmetry equations](../five-loop-completion/current_relations.py)
include the affine bare term at every vertex, the source action of all
eight graph automorphisms, the orientation of each transformed edge
and the sign on the kernel. Their rank is 46 in the 48 first-current
entries with the bare value fixed. The two free entries are the
zero-based flattened indices 46 and 47 in the table. All 252 distinct
equations vanish on the reconstructed tensor, separately in every
channel.

The independent integration of the source-10 coefficient on
$10\to11$ gives exactly $3/8$ of the bare multiplier in each channel.
The source-9 coefficient on the same edge is
$$
 \frac{1452120966389}{54753331691520000}
 +\frac{339257651}{9053130240000}\zeta(3)
 +\frac{26093}{4889808000}\zeta(3)^2
 -\frac{1345849}{17603308800}\zeta(5).
$$
Hence the 49 coefficient rows have rank two. There are 46 nonzero
first-current entries and two exact zeros.

The factor $3/8$ also follows from the
[conductance rescaling identity](../six-loop-source-polynomials/dipole.md#rescaling-a-single-conductance).
In the unit frame let $\rho$ be the current on $10\to11$ in the
direction with injection $+1$ at 10 and $-1$ at 11, and let $y$ be the
current on that edge in the direction with injection $+1$ at 9 and
$-1$ at 11. Writing $K[W]$ for the integral with insertion $W$ and
$(a)_m=\prod_{j=0}^{m-1}(a+j)$, one thus has for every $m\ge0$
$$
  K[\rho^m]=\frac{(3)_m}{(8)_m}K[1],\qquad
  K[y\rho^m]=\frac{(4)_m}{(9)_m}K[y].
$$
Both base values on the right are displayed above.

## Exact signs

The receipt orders signs by the bare answer first, then the 48 entries
in edge-major order. For $s=3,5,7$, use
$$
 \zeta(s)=\frac{1}{1-2^{1-s}}
    \sum_{n=0}^\infty 2^{-n-1}\sum_{j=0}^n
      \frac{(-1)^j\binom nj}{(j+1)^s}.
$$
Indeed the inner sum equals the integral of $(1-x)^n$ against the
probability measure $(-\log x)^{s-1}dx/(s-1)!$ on $(0,1)$. Summing
the geometric series gives the alternating zeta integral. The omitted
tail starting at $n=96$ is between zero and
$2^{-96}/(1-2^{1-s})$. Rational interval arithmetic, squaring the
positive bounds for $\zeta(3)$, separates each nonzero answer from zero.
The rank in the receipt is that of the rational coefficient matrix,
without an assumption on numerical independence.

To reproduce with NetworkX and python-flint run from this directory.

~~~sh
SV_WMAX=9 python -B direct.py 307 | cmp - direct_307.json
~~~
