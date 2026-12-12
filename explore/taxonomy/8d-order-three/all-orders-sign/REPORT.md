# Eight-dimensional weights at every order

The remaining $\mathbb C^{4|1}$ heat-versus-native sign is fixed:

$$
\boxed{\epsilon_n=(-1)^{n(n-1)/2},\qquad
\kappa_\Gamma=\frac{(-1)^{n(n-1)/2}}{|\operatorname{Aut}(\Gamma,r)|}.}
$$

The classical vertex keeps its factor $1/2$. The result applies to every
finite original holomorphic-current word. The native scalar convention
remains $I_\Gamma=(-1)^{n(n+1)/2}K_\Gamma$.

## Derivation

[PROOF.md](PROOF.md) contains the complete sign and normalization argument.
For an order-$n$ graph there are $3n+1$ bulk vertices and $4n+1$ edges.
The ungraded marked exterior coefficient is

$$\mathcal E_j=U^4\det J^{(\widehat j)}.$$

Moving the odd edge derivatives past the three-form propagators contributes
$(-1)^j$. The resulting signed heat faces have the original projective
orientation and integrate the reduced kernel $K_\Gamma$. The component
vertex is even, its six slot assignments cancel $1/6$, and vertex
orbit counting gives exactly $1/|\operatorname{Aut}(\Gamma,r)|$.
At order zero, direct differentiation of the complete cubic gives
$A_0Q_0$ with the correct factor $1/2$.

The Gaussian multiplier is

$$
A_0\left(\frac{A_0^4}{c_\Omega\pi^4}\right)^n,
\qquad c_\Omega=16,
\qquad A_0=1\ \Longrightarrow\ (16\pi^4)^{-n}.
$$

After the established positive one-loop normalization,

$$
Q_n^{\rm heat}
=A_0\left(-\frac{A_0^4}{c_\Omega\pi^4}\right)^nQ_n.
$$

This is a geometric multiplier including $n=0$, so every composition
split has the same multiplier. In Wang's four-dimensional quadratic
identity the edge-shuffle sign $(-1)^\sigma$ cancels the same shuffle
of odd edge derivatives. The existing heat proof therefore gives the
normalized all-order identity with these explicit weights. The
quadratic identity uses $3n+2$ total interaction vertices, distinct
from the $3n+1$ vertices of an individual order-$n$ operator.

The all-order argument is **[drv]**, with the local sign, normalization,
parity and graph-enumeration lemmas checked exactly as follows. No claim
is made that the unrestricted high-order quadratic identity, or every
high-order scalar integral, has been directly evaluated.

## Exact replay [chk]

Run from the repository root:

```sh
python3 explore/taxonomy/8d-order-three/all-orders-sign/verify.py
```

The deterministic [complete certificate](checks.json) retains every edge,
source, time, spanning tree, automorphism order, original exterior
coefficient and native reduced density. [Replay log](verify.log).

| Loop order | Rooted classes | Sum of inverse automorphism orders | Nonzero rational heat marks | Physical field-parity placements with every heat mark |
|---|---:|---:|---:|---:|
| 1 | 1 | $1/2$ | 5 | 30 |
| 2 | 3 | $5/3$ | 27 | 243 |
| 3 | 12 | $65/8$ | 156 | 1,872 |
| 4 | 63 | $48$ | 1,071 | 16,065 |
| Total | 79 | | 1,259 | 18,210 |

The four-loop check evaluates all original $52\times52$ marked exterior
determinants over the rationals. An independently differentiated grounded
Laplacian gives the $16\times16$ cotree minors. Both calculations agree
with the original reduced-kernel evaluator. Labels, orientations, edge
order, spanning tree, sources and positive times are independently varied.
There is one fully specified rational source/time assignment per graph;
the arbitrary-source identity is proved in PROOF.md.

Every nonzero parity assignment on the connected color tree is determined
by the unique even external bulk leg, allowed at any output or spoke.
The replay applies all corresponding left derivatives with the
three-form factors still in their original positions. It compares the
answer with the native Wick sign for every graph and heat mark.

Additional independent checks:

- 7,362 literal interleaved graded derivative products, exhaustive in the
  endpoint parities through two loops and with seeded controls at orders
  three, four, seven and twelve.
- Direct expansion of all four terms of every one-loop propagator,
  agreeing on every heat mark with the determinant factorization.
- The full $1/6$ cubic calibrated against native $Q_0$ on all 62 nonzero
  monomials of one, two or three letters in the six-letter
  $\mathfrak{su}_2$ odd-cotangent algebra; 55 images are nonzero. Rational
  reconstruction of the native arithmetic is certified by the explicit
  coefficient bound.
- The derived signs satisfy all three archived rational order-two
  equations and match the twelve independently determined order-three
  weights. These earlier fits are comparisons, not inputs to the derivation.
- Omitting the heat-mark factor $(-1)^j$ fails 590 nonzero rational
  marked comparisons, including 504 at order four.

## The first formerly unspecified order

All fourth-order weights are positive. The complete distribution is

| Automorphism order | Number of rooted graphs | Weight of each graph |
|---:|---:|---:|
| 1 | 35 | $1$ |
| 2 | 25 | $1/2$ |
| 4 | 1 | $1/4$ |
| 8 | 2 | $1/8$ |

Thus $35+25/2+1/4+2/8=48$. Each of the 63 graphs and its weight is
individually recorded in checks.json.

At every order the sign repeats with period four:

$$
(\epsilon_1,\epsilon_2,\epsilon_3,\epsilon_4)=(1,-1,-1,1),
\qquad \epsilon_{n+4}=\epsilon_n.
$$
