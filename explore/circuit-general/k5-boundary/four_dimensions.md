# The three-constant period span at every integer pole

For positive integer edge powers $\alpha_e$ and integer $q$, let $I_q(G;\alpha)$ be the absolutely convergent projective integral of $\prod_e t_e^{\alpha_e-1}/U_G^q$, where $U_G$ is the sum of spanning-tree complement monomials. For $G=K_5$ the powers sum to $6q$. For the triangular prism and $K_{3,3}$ they sum to $4q$. For all three graphs,

$$
I_q(G;\alpha)\ \in\ \mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5),
$$

where $\zeta(s)$ is the Riemann zeta function. The scalar periods span this entire space at each $q\ge4$ for $K_5$ and $K_{3,3}$ and at each $q\ge3$ for the prism.

## Lowering to four dimensions

On $K_5$ put positions 0 and 1 at $0,Q$, with $Q^2=1$. Integrate the three remaining positions with measure $d^{2q}x/\pi^q$ and distance powers $\beta_{ij}=q-\alpha_{ij}$. The resulting position integral multiplied by $\prod_e\Gamma(\beta_e)/\Gamma(q)$ is $I_q$. Strict convergence gives $0<\alpha_e<q$ and permits a neighborhood of the given dimension with these powers fixed. In the following calculation the normalized dimension is continued from $2q$ to $2q-2\epsilon$. [Position normalization and strict cuts](../k5-uniform/DERIVATION.md#1-normalization-and-the-domain)

Let $S$ be the Gram matrix of the three integration vectors projected perpendicular to $Q$. Its determinant equals the four-vector Gram determinant including $Q$. For the same integrand $F$ in dimensions $d+2$ and $d$, write the normalized integrals as $\int_{d+2} F$ and $\int_d F$. The normalized measure for the three longitudinal coordinates and the six independent entries of $S$ has density $(\det S)^{(d-5)/2}/[\pi^3\Gamma((d-1)/2)\Gamma((d-2)/2)\Gamma((d-3)/2)]$ on positive definite $S$. Taking the ratio of its three radial gamma factors gives

$$
\int_{d+2}F=\frac{8}{(d-1)(d-2)(d-3)}\int_d(\det S)F .
$$

Use $d=4+2j-2\epsilon$ for $0\le j<q-2$. Every denominator is nonzero at $\epsilon=0$. Thus the original integral is a regular rational factor times the integral with numerator $(\det S)^{q-2}$ at $4-2\epsilon$. In particular the final shift at $\epsilon=0$ has factor $8/(3\cdot2\cdot1)=4/3$. [Gram measure and determinant](../k5-uniform/DERIVATION.md#2-exact-gram-change-of-dimension)

Write $\xi_{ij}=|x_i-x_j|^2$. The identity $2x_i\cdot x_j=\xi_{0i}+\xi_{0j}-\xi_{ij}$ expresses the Gram numerator as a rational polynomial in the nine nonconstant distances. Expand it **before taking the finite part**. The successive Gram identities and the polynomial expansion are meromorphic identities. For example, with independent denominator powers and fixed polynomial degree, choose a sufficiently large dimension $d$ and powers near $d/5$ on the finite complete graph. Pair and triple collision margins and the margins at infinity then grow linearly with $d$. All of the finitely many monomial shifts are integrable there. Continuation gives the identity at the required integer powers. Equivalently the dimensional shift follows at fixed Schwinger parameters by taking Gaussian moments. Terms with divergent four-dimensional limits retain their Laurent poles. [Boundary continuation](README.md#removing-the-first-edge)

## A regular first deletion

If any nonconstant distance has exponent zero or negative in the denominator, omit that line, retaining its nonnegative power in the numerator. The other eight possible propagator lines are two routings of an ordinary planar three-loop propagator integral. Indeed, the five-position graph with this line omitted is the triangular bipyramid, dual to the prism. The momentum on each dual edge is the difference of its adjacent face positions. The fixed difference $Q$ cuts one of the two prism edge orbits. The three independent integration momenta are related to the three positions by a linear change with absolute determinant one. Any omitted distance is the squared sum of the two differences along a path of length two. It is a scalar polynomial numerator of this ordinary cut. Zero powers on any further lines are permitted.

If all nine exponents are positive, take two integrated positions $x,y$. Let $a$ be the denominator power on $xy$ and $b_j,c_j$ those on $xj,yj$ for the other three vertices $j$. In the divergence at $x$ with vector $x-y$, the multiplier of the unshifted integral is

$$
4-2\epsilon-2a-\sum_{\substack{j\notin\{x,y\}\\\mathrm{other\ vertices}}}b_j .
$$

For each $j$, the two terms on the right raise $b_j$ by one. One lowers $a$ by one with coefficient $b_j$. The other lowers $c_j$ by one with coefficient $-b_j$. This follows by substituting $2(x-y)\cdot(x-x_j)=\xi_{xy}+\xi_{xj}-\xi_{yj}$ under the divergence. At every interior step,

$$
2a+\sum_{\substack{j\notin\{x,y\}\\\mathrm{other\ vertices}}}b_j\ \ge\ 2+3=5 .
$$

Every division is regular at four dimensions. Each term lowers $a+\sum_{j\notin\{x,y\},\ \mathrm{other\ vertices}}c_j$ by one. The first zero is on a nonconstant line and terminates that branch. This proves a finite reduction to polynomial-numerator three-loop cuts with **regular rational coefficients**. Performing the deletion at the original dimension can instead require a first-order Laurent coefficient of the cut. [Original deletion formula](README.md#the-poles-of-the-explicit-coefficients)

## Finite part of the ordinary cuts

Use the Chetyrkin–Tkachov reduction for an ordinary massless three-loop propagator with arbitrary integer line powers and a scalar polynomial numerator. In the $G$ scheme its pole and constant coefficients have the three-loop structure in Table 1 of Baikov–Chetyrkin. Through order zero the only irrational terms are a simple-pole or constant multiple of $\zeta(3)$, a constant multiple of $\zeta(5)$, and the $\zeta(4)$ tied to the $\zeta(3)$ residue by their hatted-zeta identity. Explicitly, if the coefficient of $\zeta(3)/\epsilon$ is $b$, the coefficient of $\zeta(4)$ is $3b/2$. Each rational coefficient multiplying a cut above is regular, so these same statements hold for their sum. [Chetyrkin–Tkachov, (2.2)–(2.3) and §§4–6](https://doi.org/10.1016/0550-3213(81)90199-1) · [Three-loop master depths, (28), and even-zeta theorem, (95) and §7.2](https://arxiv.org/pdf/1004.1153) · [Three-loop pole and constant coefficients, Table 1 and (3.1)](https://arxiv.org/pdf/1804.10088)

The relative factor can also be checked in the gamma functions. For one bubble with powers $1+a\epsilon,1+b\epsilon$, divide by the common unit bubble after extracting rational factors. From the Euler product, the coefficient of $\zeta(n)\epsilon^n$ in the logarithm is obtained by subtracting the value at $a=b=0$ from the polynomial below and dividing by $n$.

$$
(-1)^n\big[(1+a+b)^n-a^n-b^n\big]+(1+a)^n+(1+b)^n-(2+a+b)^n.
$$

The normalized coefficient at $n=2$ is zero. At $n=3,4$ the coefficients are respectively $-2$ and $-3$ times $a^2b+a^2+ab^2+3ab+2a+b^2+2b$. The common scheme multiplier per loop is analytic with value one at zero. All terms have three loops, so its cube leaves the limit of the full regular sum equal to the repository's normalized limit.

The residue of that sum is $r+b\zeta(3)=0$, with $r,b\in\mathbb Q$. The irrationality of $\zeta(3)$ gives $r=b=0$. Consequently the $\zeta(4)$ coefficient vanishes. The finite part lies in the stated three-constant space. This proof uses no independence assumption involving $\zeta(5)$.

## The four-loop cores and sharpness

For the prism or $K_{3,3}$, cutting any edge at unit momentum gives an ordinary three-loop propagator directly in dimension $2q$. In a chart fixing another time, integrating the cut time gives the beta factor $\Gamma(\alpha_e)\Gamma(q-\alpha_e)/\Gamma(q)$. Comparison with the three-loop Schwinger scale integral leaves the overall normalization $\prod_e\Gamma(\alpha_e)/\Gamma(q)$. The same Gram shift now inserts a polynomial in the four scalar momenta. All the propagators already belong to the ordinary three-loop family, including the nonplanar cut of $K_{3,3}$. The preceding finite-part proof applies. [Cut derivation](../../nonSP/verify/k33_forcer/README.md)

For a purely holomorphic bulk graph, the spanning-tree determinant expresses every finite product of original currents at rational sources as a rational combination of individually convergent positive-integer scalar monomials. Series and parallel integrations have rational beta factors. Through four loops the surviving primitive cores are the tetrahedron, the four-spoke wheel, the prism and $K_{3,3}$. The wheel residue formula and the two cut reductions therefore put every coefficient of these bulk insertions in the same three-constant space. [Convergent tree expansion](../twistor-wheel-periods/README.md#a-finite-sum-of-individually-convergent-integrals) · [Core classification](../../nonSP/verify/prism_forcer/README.md#four-loop-catalog-on-mathbbc2) · [Wheel periods](../core-period-closure/README.md)

In coefficient order $1,\zeta(3),\zeta(5)$ three period rows give the determinants below.

| Graph | $q$ | Determinant |
|---|---:|---:|
| Prism | 3 | $5/36$ |
| $K_{3,3}$ | 4 | $-67/38880$ |
| $K_5$ | 4 | $-1/3240$ |

For example, in the $K_5$ edge order $01,02,03,04,12,13,14,23,24,34$, the three inputs $(1,1,2,2,3,3,3,3,3,3)$, $(1,1,2,3,3,3,2,3,3,3)$ and $(1,1,2,3,3,3,3,3,3,2)$ give the matrix

$$
\begin{pmatrix}
-5/12&-13/12&5/3\\
19/360&73/360&-5/18\\
11/120&13/60&-1/3
\end{pmatrix}.
$$

Multiplying each integrand by $U_G/U_G$ expresses it as a sum at $q+1$ with the powers on one spanning-tree complement raised by one. Every summand is positive and bounded by the old integrand. Thus the scalar spans are nested, proving equality at every level claimed above. [Inputs and rational minors](four_dimensions_checks.json)

## Finite-level checks

The [replay](verify_four_dimensions.py) compares all five rational master coefficients, before Laurent expansion, between deletion at the starting dimension and [lowering before deletion](four_dimensions.py). For efficiency the program can identify an ordinary cut at an intermediate dimension and transport its full rational master vector to four dimensions. The comparison includes both boundary obstructions, a relabeling with a surviving nine-denominator term at four dimensions, every level-four scalar orbit and the symmetric level-five integral. The independent upward tables give the same finite parts. The uniform level-ten integral has ten equal powers.

$$
I_{10}(K_5;6,6,6,6,6,6,6,6,6,6)
=-\frac{1417432087}{5602076992512000}
-\frac{3886573}{8645180544000}\zeta(3)
+\frac{5}{6534528}\zeta(5).
$$

All fifteen completed position powers are four. Each triangle has sum twelve, so this is a generic input in the repository's classification. After one Gram shift all 130 terms converge individually. The verifier evaluates them in all six completed frames and by the independent scalar formula in a fixed frame. Three dimension identities at the preceding level each contain this input and sum over all 125 spanning trees. [Level-ten values and complete checks](four_dimensions_checks.json)

~~~sh
python3 explore/circuit-general/k5-boundary/four_dimensions.py 3 1 1 2 2 2 2 2 2 2 2 --form /path/to/form --forcer /path/to/forcer
python3 explore/circuit-general/k5-boundary/verify_four_dimensions.py --form /path/to/form --forcer /path/to/forcer
~~~
