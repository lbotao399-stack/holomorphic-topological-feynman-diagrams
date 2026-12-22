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

## Closure through six gives exactness through five

Suppose $R$ has degree twenty-seven and $(d_g+d_X)R$ vanishes through six vectors. There exists a degree-twenty-six $Y$ in $K$ with
$$
                    R=(d_g+d_X)Y\quad\text{through five vectors}.
$$
For this shorter assertion it is essential to control the equation in the second copy at six vectors. Its gauge degree is twenty-two, and the degree-twenty-one term at six vectors in $R$ need not vanish on the gauge page.

Lift the class of $R$ to the resolution in the quotient through six. This changes $R$ on augmentation by at most a boundary in that quotient. Write $\delta$ for the part of the resolution differential multiplying into the second copy, including the total sign. It raises the second-copy count by one and anticommutes with both differentials preserving that count. Write $d_0$ for the gauge differential preserving the count, including the Koszul multiplication into $K$.

At count zero remove the terms through five by boundaries. In detail, at the lowest remaining vector count $h\le5$, the $d_0$-class is transport closed by the equation at $h+1$. The table supplies a transport primitive on this page. Lift that primitive by a $d_0$-cocycle, subtract its total differential and remove the resulting $d_0$-boundary at $h$. This leaves at count zero only a $d_0$-closed six-vector term $A$. At count one the same procedure applies through four vectors. Write $B$ for the remaining five-vector term there. Then
$$
             d_0 B=0,\qquad d_X[B]=-\delta[A].
$$
Here the right side comes from the pointwise map
$$
 \delta\colon H^{21}(G)\longrightarrow H^{20}(G)\otimes H^2(V).
$$
There is no four-form summand since $H^{17}(G)=0$.

Let $I$ denote the image of this map at the point. It is a transport module, and the integrated image with any number of vector slots is precisely the integrated module with coefficient $I$. To check the latter fact, $\delta$ commutes with translations and with the auxiliary projective operators, since both act as derivations on cyclic products. On point gauge cohomology the two actions are adjoints. Thus both preserve $I$ and its orthogonal complement in the target. The orthogonal splitting is homogeneous and translation-equivariant, so the inclusion remains injective after integrating with spectators. The source surjects onto $I$ also after taking coinvariants. The same positive Koszul estimate as above gives translation freeness on $I$. Its generator space modulo translations is a quotient of that for $H^{21}(G)$ as a linear group representation.

In particular every generator of $I$ has first row at most seven and fifth row at least one by the [degree-twenty-one calculation](eleven-six/#gauge-degree-twenty-one-without-a-current). Filtering by generator degree now gives zero integrated transport cohomology in degree six for $I$, by the [six-vector theorem](eleven-six/). No nonlinear equivariance of the orthogonal splitting is used.

Although $A$ has no prescribed outgoing transport equation, $\delta[A]$ is transport closed in the full module $I$, since it is $-d_X[B]$ in the target and the inclusion with seven vector slots is injective. Choose a five-vector class $D$ in the source with
$$
                         d_X\delta D=d_X[B] .
$$
Indeed first take the transport primitive in $I$ and then lift it along the surjection onto $I$. Subtract the total differential of a $d_0$-closed representative of $D$ at count zero. No lower vector term is introduced at that count. At count one the new five-vector class $[B]-\delta D$ is transport closed and is removable by the table. All higher counts have zero gauge page at five vectors since $22-2\cdot2<19$. At each such count use the equation through five to remove the terms through four, then remove the five-vector gauge boundary directly. This finishes the induction without discarding any needed outgoing equation.
