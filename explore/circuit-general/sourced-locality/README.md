# Subnetwork locality with nonzero Fourier sources at finite cutoffs

The subnetwork calculation now applies to every nonnegative pair
$(H,T)$, arbitrary balanced holomorphic sources and real topological
Fourier momenta, and every finite word of **original** currents.
It is an identity of the original Gaussian and heat forms at positive
edge times. Integrating it on any finite marked heat boundary preserves
the identity. It does not use the vanishing of a local bulk limit.

The new data beyond the centered calculation are the transferred Fourier
source, the internal Fourier energy, the affine original-current term,
and the full internal covariance. Omitting any one can change the answer.
In particular, there are explicitly nonzero finite-cutoff examples at
$T=2$ and $T=3$, where the local positive-loop bulk limit vanishes.

Implementation: [`htk.sourced_locality`](../../../code/htk/sourced_locality.py).
Independent exact replay: [verify.py](verify.py), [checks.json](checks.json).
The successful default comparison is recorded in [verify.log](verify.log).
The prior centered result is [locality](../locality/REPORT.md); the separate
local-limit theorem is [bulk Fourier momentum](../bulk-fourier/README.md).

## 1. Original Gaussian, with all edge observables retained

Let $B$ be the original grounded incidence matrix and $t$ the positive
diagonal matrix of edge times. As in the existing kernel convention,

$$
\Lambda=B^{\mathsf T}t^{-1}B,\qquad
U=\left(\prod_e t_e\right)\det\Lambda.
$$

For each real coordinate, the grounded vertex field $x$ has Gaussian
weight $\exp(-x^{\mathsf T}\Lambda x+2\mathrm i\kappa^{\mathsf T}x)$.
The original real edge observable is $t^{-1}Bx$. The complete normalized
generating integral, with one auxiliary edge source $u$ per real
coordinate, is

$$
\begin{split}
&\pi^{-(|V|-1)T/2}
\int \exp\!\left[-\operatorname{tr}(x^{\mathsf T}\Lambda x)
 +2\mathrm i\operatorname{tr}(\kappa^{\mathsf T}x)
 +\operatorname{tr}(u^{\mathsf T}t^{-1}Bx)\right]dx\\
&=(\det\Lambda)^{-T/2}
\exp\!\left[-\operatorname{tr}(\kappa^{\mathsf T}\Lambda^{-1}\kappa)
 +\mathrm i\operatorname{tr}(u^{\mathsf T}t^{-1}B\Lambda^{-1}\kappa)
 +\frac14\operatorname{tr}
   (u^{\mathsf T}t^{-1}B\Lambda^{-1}B^{\mathsf T}t^{-1}u)\right].
\end{split}
$$

Differentiating in any finite collection of the original entries of $u$
therefore generates all original current moments, including repeated
edges and different real coordinates. No edge variable is discarded.
The holomorphic original current is the deterministic covector

$$y=t^{-1}B\Lambda^{-1}\lambda.$$

It is retained with its free holomorphic index; products of arbitrary
finite original holomorphic currents multiply the resulting heat form.
The root source in each coordinate is fixed by total source conservation.

## 2. Exact elimination of one interior

Choose a set of non-root interior vertices, denoted by $\circ$, and let
$R$ contain the remaining grounded vertices. For an edge subnetwork its
interior consists of its vertices incident to no complementary edge;
the grounded root always stays on its boundary. Partition $\Lambda$,
$\lambda$ and $\kappa$ in this vertex order. The harmonic extension and
reduced grounded Laplacian are

$$
E=-\Lambda_{\circ\circ}^{-1}\Lambda_{\circ R},\qquad
\Lambda'=\Lambda_{RR}
-\Lambda_{R\circ}\Lambda_{\circ\circ}^{-1}\Lambda_{\circ R}.
$$

Both inverses exist because the original grounded Laplacian is positive
definite. The complete transferred sources are

$$
\lambda'_R=\lambda_R+E^{\mathsf T}\lambda_\circ,\qquad
\kappa'_R=\kappa_R+E^{\mathsf T}\kappa_\circ.
$$

Integrating $x_\circ$ gives the prefactor

$$
(\det\Lambda_{\circ\circ})^{-T/2}
\exp\!\left[-\operatorname{tr}
(\kappa_\circ^{\mathsf T}\Lambda_{\circ\circ}^{-1}\kappa_\circ)\right]
$$

and the reduced Gaussian with Laplacian $\Lambda'$ and Fourier source
$\kappa'_R$. Inside every polynomial insertion one must simultaneously
substitute

$$
x_\circ=E x_R+\mathrm i\Lambda_{\circ\circ}^{-1}\kappa_\circ+\eta,
\qquad
\langle\eta\rangle=0,\qquad
\langle\eta\eta^{\mathsf T}\rangle
=\frac12\Lambda_{\circ\circ}^{-1}.
$$

Here $\eta$ is independent of the reduced field and different real
coordinates of $\eta$ are independent. This notation is a Gaussian
moment identity: it follows by completing the square with auxiliary
linear sources. It does not require choosing a complex integration
cycle. The original real Gaussian Fourier integral is entire in those
sources, and differentiation under its integral is justified by Gaussian
domination.

To state the original-edge substitution explicitly, separate the columns
of $t^{-1}B$ into the retained and interior vertex sets. The original
current becomes

$$
\begin{split}
t^{-1}Bx={}&
\bigl((t^{-1}B)_{[:,R]}+(t^{-1}B)_{[:,\circ]}E\bigr)x_R\\
&+\mathrm i(t^{-1}B)_{[:,\circ]}
 \Lambda_{\circ\circ}^{-1}\kappa_\circ
 +(t^{-1}B)_{[:,\circ]}\eta.
\end{split}
$$

Consequently the internal covariance on **all original edge pairs** is

$$
\frac12(t^{-1}B)_{[:,\circ]}\Lambda_{\circ\circ}^{-1}
          (t^{-1}B)_{[:,\circ]}^{\mathsf T}.
$$

This includes contacts between original currents that appear in different
factors of the final heat form. Treating the two factors as independent
after removal of the interior loses these terms.

For a holomorphic source, the same block solve gives

$$
\begin{split}
y={}&
\bigl((t^{-1}B)_{[:,R]}+(t^{-1}B)_{[:,\circ]}E\bigr)
 (\Lambda')^{-1}\lambda'_R\\
&+(t^{-1}B)_{[:,\circ]}
  \Lambda_{\circ\circ}^{-1}\lambda_\circ.
\end{split}
$$

This is an equality of the full covectors, including sources at every
removed vertex. The affine second term is required even if the reduced
network has only two terminals.

## 3. Normalization, energy, and repeated elimination

The block determinant identity gives

$$
\det\Lambda=\det\Lambda_{\circ\circ}\det\Lambda'.
$$

The complete source energy splits exactly:

$$
\operatorname{tr}(\kappa^{\mathsf T}\Lambda^{-1}\kappa)
=\operatorname{tr}(\kappa_\circ^{\mathsf T}
                    \Lambda_{\circ\circ}^{-1}\kappa_\circ)
 +\operatorname{tr}((\kappa'_R)^{\mathsf T}(\Lambda')^{-1}\kappa'_R).
$$

The reduced source, affine current map, covariance, determinant and
energy must all be retained when another interior is removed. The
result is independent of grouping and order. Indeed the product of two
successive unit-triangular block changes of variables is the block change
for their union. Completing both squares gives the same original
generating integral in Section 1. Its coefficients in every finite
original-edge source monomial agree. Equivalently, block Gaussian
elimination gives the usual associative Schur complement together with
the displayed determinant and energy identities. This proves the claim
for nested interiors as well as for disjoint ones. It does not assume
that the two removed interiors have no edges between them.

In the implementation, `eliminate(vertices)` returns a new network with
the original edge observable map. `eliminate_subnetwork(edges)` chooses
the interior from the original edge set. Arbitrary sequences of the
former operation permit subsequent elimination after response edges
have appeared. `data()` returns the full original current means,
covariance, holomorphic currents, Fourier energy and determinant.

## 4. The original heat form at every $(H,T)$

Let $C$ be the unchanged oriented original cycle matrix and $n$ the loop
number. The real block in each topological direction is the Gaussian
expectation of

$$
\bigwedge_{r=1}^n\left(\sum_e C_{re}w_e\,dt_e\right).
$$

Its coefficient on an ordered set of $n$ distinct edges is the cycle
minor times the corresponding original current moment. Each holomorphic
block has the same cycle minor times the product of the deterministic
currents $y_e$. Wedge the real blocks first and then the holomorphic
blocks, in the existing edge and coordinate order. The common scalar
factor is

$$
e^{-\operatorname{tr}(\kappa^{\mathsf T}\Lambda^{-1}\kappa)}
U^{-H-T/2}.
$$

After factoring $\mathrm i^{nT}$, the real Wick recurrence uses the real
current mean and **minus** its real covariance for each pair. This follows
because replacing two means by one covariance lowers the power of
$\mathrm i$ by two. On distinct edges the pair is therefore
$+(C^{\mathsf T}(CtC^{\mathsf T})^{-1}C)_{ef}/2$, agreeing with the
original Fourier kernel convention.

Sections 1--3 preserve every moment in this wedge and the complete
normalization. Thus they preserve every omitted-edge coefficient of the
heat form, with all holomorphic-current insertions. No dimension or loop
parity vanishing is needed. In particular the assertion remains an
identity when a real block has a nonzero mean, when $n$ is odd, and when
$T\ge2$.

For $0<\varepsilon<L<\infty$, the original times on a marked boundary
lie in a compact positive cube. All response matrices are smooth there,
all Gaussian eigenvalues have a positive lower bound, and any fixed
polynomial insertion has an integrable common Gaussian majorant.
Fubini and differentiation therefore give the same integral before and
after subnetwork elimination on every original marked face, and on
their oriented sum. The original time domain and its face orientation
are unchanged. Singular limiting cutoffs are a separate convergence
question; the existing bulk-Fourier theorem handles the local limit.

## 5. Explicit nonzero controls in two and three real dimensions

Take the oriented polygon with $T+1$ vertices and edges in cyclic order,
root its last vertex, set $H=0$, and give the $T$ non-root vertices the
columns of the identity Fourier-source matrix. The grounded incidence
minor is triangular with determinant one. Hence the complete factored
density is

$$
\frac{(-\mathrm i)^T
       e^{-\operatorname{tr}\Lambda^{-1}}}
     {(t_0+\cdots+t_T)^{T/2+1}}.
$$

At equal times $t_e=s$,

$$
\operatorname{tr}\Lambda^{-1}=\frac{sT(T+2)}6.
$$

On the complete marked boundary $\min t_e=1$, $\max t_e\le9/8$, each
of the $T+1$ faces has volume $(1/8)^T$. The energy is monotone in each
resistance by the minimum-energy characterization of the original
current. This gives the following strict bounds for the absolute scalar
coefficient after removal of its common phase:

$$
T=2:\qquad
\frac{e^{-3/2}}{243}
<\left|\int_{\partial_{\mathrm{UV}}[1,9/8]^3}\Omega\right|
<\frac{e^{-4/3}}{192},
$$

$$
T=3:\qquad
\frac{\sqrt2\,e^{-45/16}}{7776}
<\left|\int_{\partial_{\mathrm{UV}}[1,9/8]^4}\Omega\right|
<\frac{e^{-5/2}}{4096}.
$$

The actual phases are $-1$ and $\mathrm i$, respectively. The replay
also gives independent strict rational intervals using the original
finite-boundary evaluator. These are finite-cutoff amplitudes; neither
is a counterexample to the vanishing local limit.

## 6. Exact replay and scope

```sh
python3 explore/circuit-general/sourced-locality/verify.py
```

The independent verifier uses a second matrix library for the original
vertex Gaussian and the original cycle-covariance exterior algebra for
the full heat forms. It compares every original mean, every covariance
entry, determinant, energy, all omitted-edge coefficients, finite
holomorphic-current words, and topological-current moments through
degree six. It checks all vertex-elimination orders on the smaller
graphs and twelve independent orders on the larger ones. Cases include
purely holomorphic graphs, $T=1,2,3$, mixed $(H,T)=(1,2),(2,2),(1,3)$,
and the four-loop non-series-parallel $K_{3,3}$.

| Exact comparison | Count |
|---|---:|
| Vertex elimination orders | 261 |
| Original Gaussian data entries | 1,905 |
| Original omitted-edge form coefficients | 189 |
| Complete holomorphic-current word comparisons | 420 |
| Topological-current moments through degree six | 1,680 |
| Nonzero original forms among the 33 assignments | 30 |

Negative controls separately remove the internal covariance, the
internal energy, the affine Fourier current, or the transferred Fourier
source. They fail on the original forms or Gaussian data. The certificate
retains all input graphs, rational sources and times, complete factored
densities and original exterior coefficients.
The four omissions are rejected on 17, 29, 28 and 27 assignments,
respectively. No sampled equality is used as a substitute for the
all-word generating-integral proof.

The theorem is the finite-cutoff composition identity for every finite
original-current word. It does not supply a finite constant basis for
every remaining Schwinger integral, an evaluation of arbitrary defect
integrals, or a replacement proof of the ultraviolet convergence theorem.
