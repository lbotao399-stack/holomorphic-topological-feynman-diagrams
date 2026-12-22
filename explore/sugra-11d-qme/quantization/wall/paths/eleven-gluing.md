# Gluing the determinant-eleven trace calculation

Let $K$ be the [orthogonal trace kernel](README.md) in dimension sixteen on integrated positive jets. Use derivative weight $55+h$ at vector count $h$. The gauge splitting $d_g$ and vector transport $d_X$ satisfy
$$
                         H^{27}(K,d_g+d_X)=0 .
$$
The same vanishing holds in the quotient by terms with more than nine vector arguments. In particular closure through nine gives a primitive through eight. The assertion concerns the evaluation kernel. It does not prescribe the contact source.

## Order of the filtrations

Resolve with the [two copies of the cycle complex](higher/cycles.md#a-resolution-with-two-copies-of-the-cycles). For the first copy take $G$, the tensor of $K$ with the shifted exterior factors on the cycle complex $V$, using Koszul multiplication into $K$. Add the graded symmetric algebra on the second copy of $V$ and use the difference of the two multiplications. The diagonal resolution is split over the first copy before imposing gauge splitting. Augment by multiplying the second copy into $K$. At fixed vector count the resulting quasi-isomorphism for the gauge differential survives integration. Indeed the five-translation Koszul complex computes ordinary coinvariants on each term, by [freeness](README.md#why-integration-costs-no-additional-gauge-degrees) on $K$ with arbitrary spectators. Transport acts on the actual cyclic cochains by derivations and commutes with the augmentation. Thus the augmented comparison also holds for the total differential by filtering by vector count, including with the indicated cutoff.

On this resolution first filter by **at least** the given number of second-copy factors. Only multiplication into the second copy raises this number. In each associated term filter by vector count and compute gauge cohomology. At total degree twenty-seven the coefficients are
$$
 H^Q(G)\otimes\operatorname{Sym}^{b_2}H^2(V)
             \otimes\operatorname{Sym}^{b_4}H^4(V),
 \qquad Q+h+2b_2+4b_4=27 ,
$$
with vector arguments and total translations understood. Here $b_2,b_4$ count the closed two- and four-form currents. Integration commutes with this step by the [projective action on $G$](higher/cycles.md#a-resolution-with-two-copies-of-the-cycles). The commutator estimate uses derivative weight at least seventeen from $K$ alone. It applies also to cohomology since both adjoint projective operators commute with the differential. The [endpoint bound](README.md#width-on-five-derivative-directions) on the no-cycle quotient gives $Q\ge19$.

Within the resulting transport complex one may eliminate translations on $H^Q(G)$ and [filter by generator degree](eleven/#passing-from-point-rows-to-transport-coefficients). The undifferentiated actions cancel by integration by parts and zero divergence. The linear action remains, while higher jets lower the generator degree. The currents retain their full Lie derivatives. The special one-vector test without currents in the [low-degree calculation](eleven-scalar/hooks.md#necessary-spatial-types) instead uses the skew potential directly on the free translation module, before this last filtration. Thus no transport-equivariant splitting of generators or cycles is required.

## Exhaustion

For each listed $Q$ include every pair $b_2,b_4\ge0$ satisfying $b_2+2b_4=(27-h-Q)/2$. The last numerical column counts the resulting triples $(Q,b_2,b_4)$.

| $h$ | $Q$ | Count | Vanishing test |
|---:|---|---:|---|
| 0 | 27, 25, 23, 21, 19 | 9 | [Scalar](eleven-scalar/), [currents](eleven-scalar/hooks.md) |
| 1 | 26, 24, 22, 20 | 6 | [Generator tests](eleven-scalar/hooks.md) |
| 2 | 25, 23, 21, 19 | 6 | [Generator tests](eleven-scalar/hooks.md) |
| 3 | 24, 22, 20 | 4 | [Generator tests](eleven-scalar/hooks.md) |
| 4 | 23, 21, 19 | 4 | [Generator tests](eleven-scalar/hooks.md), [two two-forms](eleven-two/) |
| 5 | 22, 20 | 2 | [No current](eleven/), [one two-form](eleven-cycle/) |
| 6 | 21, 19 | 2 | [No current](eleven-six/), [one two-form](seven-transport/current.md) |
| 7 | 20 | 1 | [Degree-twenty generators](eleven-cycle/#the-translation-generators-of-gauge-degree-twenty), [seven vectors](seven-transport/) |
| 8 | 19 | 1 | [Degree-nineteen generators](nineteen.md), [eight vectors](eight-transport/) |

The scalar without a current requires the [second differential](eleven-scalar/#the-remaining-line), since $295-15-279=1$ on the preceding page. At seven vectors every required weight obeys $6\le\lambda_5\le\lambda_1\le8$. At eight vectors the generator is $(\det E)^3\otimes\operatorname{Sym}^2(\Lambda^2 E)$ for the first-jet space $E$. All 35 positions vanish after transport. Higher vector counts have $Q\le18$ already on the gauge page.

In the quotient through nine the outgoing transport tests through $h=8$ are unchanged, including the test on nine arguments. At $h=9$ the gauge page itself is zero in total degree twenty-seven. Thus the entire diagonal vanishes also in this quotient. All filtrations are finite at fixed weight and total degree. Passing back through them and augmenting proves both assertions.
