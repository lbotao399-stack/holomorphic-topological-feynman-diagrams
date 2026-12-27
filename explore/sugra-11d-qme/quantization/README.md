# Perturbative quantization of the minimal twist of M-theory

**Subscore at registration, 0/100.** The reference point is [6419584](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/tree/64195845b6df2e817e4d97aa4b041cc1b717d9f1) on 22 December 2026. This is a separate question from the [earlier problem list](../../../subject/PHYSICS_PROBLEMS.md#9-quantum-consistency-of-the-minimal-eleven-dimensional-twist).

Use the [minimal eleven-dimensional theory](https://arxiv.org/abs/2111.03049) on $\mathbb R\times\mathbb C^5$. Work near the flat vacuum, preserving holomorphic translations, the volume and the vacuum. Require finite-order local differential polynomials at each perturbative order and field arity, including zero field strength. Allow the physical curvature correction. The [linear density tadpole](../curvature-coupling/even-weights/physical.md) changes the vacuum. The [enlarged formal theory](../curvature-coupling/even-weights/tadpole/) with that tadpole, the [further twist on the puncture](../further-twist/coherence/), the [planar response](../curvature-coupling/fourth-order/planar-bracket/all-orders.md) and [four-plane solution](../curvature-coupling/fourth-order/rank-four/hodge/) are included in the baseline. No credit is assigned for repeating them.

## Scoring rules fixed before the new calculation

| Required result | Credit |
|---|---:|
| Fourth order, successively solve the unrestricted one-, three-, five- and seven-form equations in the [polynomial criterion](../curvature-coupling/fourth-order/affine/), with common choices for lower coefficients | 5 each |
| Recover a simultaneous fourth-order Ward primitive, including the ten constant-form conditions, positive derivatives and regular dependence on the cubic coupling | 5 |
| Lift the fourth-order solution to the full fields including density and potential gauge transformations | 5 |
| Fifth order on all fields with the same branch and the fourth correction inserted | 5 |
| Sixth order on all fields, including the genuine four-loop contact and lower insertions | 10 |
| Uniform control of the full obstruction at every higher order, including the origin and any necessary choices at lower orders | 20 |
| Construct the resulting formal local interaction and prove its quantum master equation coefficientwise on the full fields | 10 |
| Obtain compatible effective interactions at every positive scale, with the renormalized master equation on arbitrary compactly supported fields | 10 |
| Prove the renormalization group composition and gauge-fixing comparison for this solution | 5 |
| Construct and verify the action of the [residual symmetries](https://arxiv.org/pdf/2506.02246v3#page=25) and their quantum Ward identities up to coherent homotopy | 10 |

Equivalent proofs earn the corresponding points. A general theorem may subsume successive equations. A rank bound, a restricted family or a conditional comparison does not by itself earn the corresponding points. Require exact evidence for finite claims. A genuine uncancellable anomaly would settle a negative existence question, and will be recorded separately. **100 requires the construction.** No uniqueness claim or removal of the twist is required.

### Intermediate progress from 35 to 45

The original ten points for sixth order are divided as follows. Keep the full fifth-order solution fixed across every simultaneous test, allowing a joint change of representatives with its induced terms. Count only unrestricted polynomial equations. The score at the last complete curvature order is reported separately.

| Score reached | Additional requirement at sixth order |
|---:|---|
| 36 | Solve the one-form equation with the four-loop term included |
| 37 | Extend the same solution to three forms |
| 38 | Extend it to five forms |
| 39 | Extend it to seven forms |
| 40 | Extend it to nine forms |
| 41 | Extend it to eleven forms |
| 42 | Complete the thirteen- and fifteen-form equations |
| 43 | Obtain one primitive annihilated by the ten constant two-form actions |
| 44 | Restore the cubic coupling regularly, including the zero-coupling equations |
| 45 | Lift to all density arities and potential gauge transformations and verify the full sixth-order equation |

If a different construction solves the same equations it receives the same points. The other milestones and the 100-point target are unchanged.

### Intermediate progress from 39 to 40

Keep the nine-field-strength endpoint fixed. On the [determinant-ten route](wall/ten.md), each completed test below contributes one tenth of that point. The entries can be checked independently. The last entry requires all the others or a direct proof of the physical equation. A different route proving it earns the full point without duplicate credit.

| Test | Requirement |
|---|---|
| 1 | [Eliminate three or more vector arguments](wall/paths/skew4/) in the degree-twenty-five trace obstruction, including [the six-vector entry](wall/paths/vectors/) |
| 2 | [Eliminate two vectors and the remaining products of cycles](wall/paths/higher/cycles.md) |
| 3 | [Resolve the one-vector term](wall/paths/higher/coupled.md) |
| 4 | [Resolve the scalar integral, giving the required trace comparison](wall/paths/higher/integrated.md) |
| 5 | [Remove the one- and three-vector bulk terms at ten](wall/ten.md#the-first-two-components) with the common lower solution |
| 6 | Lift the combined lower wall insertion as a closed formal cochain through seven vectors, or cancel it there |
| 7 | Prove exactness of its ten-current projection through five vectors |
| 8 | Remove the five-vector bulk term and prove exactness of the resulting nine-current insertion through seven vectors |
| 9 | Obtain a simultaneous auxiliary bulk solution through determinant ten and auxiliary power twelve |
| 10 | Match the physical corrections through fifth order and prove the nine-field-strength equation for that choice |

### Inside the scalar test

Test 4 contributes at most 0.10. Split it into ten checks of 0.01 each. Use the [no-cycle resolution](wall/paths/higher/cycles.md), with $\ell$ the endpoint excess and $m$ the number of omitted even-even singletons. Here $m$ is unrelated to the power of the auxiliary parameter. The end result required is the vanishing of the scalar obstruction after integration. Direct proof of that result completes the test, with no further credit for intermediate steps.

| Check | Requirement |
|---|---|
| 1 | [Remove all higher endpoint terms before integration](wall/paths/higher/scalar.md) |
| 2 | [Compare the joining and translation operators simultaneously with the determinantal resolution](wall/paths/pair.md) |
| 3 | [Reduce the scalar integral to the endpoint equations with the translation variables eliminated](wall/paths/higher/translation.md) |
| 4 through 9 | [Eliminate the remaining scalar classes](wall/paths/higher/integrated.md#the-possible-representations) at each of the six costs $6-m=0,1,2,3,4,5$ in the filtered equations, keeping every incoming and outgoing condition used |
| 10 | [Treat cost six and deduce the integrated trace comparison](wall/paths/higher/integrated.md#exact-rank-test), including products and vector transport |

### Inside the joint insertion test

Test 6 contributes at most 0.10. On the route through the [smaller exceptional model](wall/minimal/), each of the following checks contributes 0.01. Solve the equations with the same lower choices, including all induced changes. The last check requires the combined identity of [order ten](wall/ten.md), with no unlifted source. A direct closed lift of the joint insertion completes test 6 without duplicate credit.

| Check | Requirement |
|---|---|
| 1 | [Remove the three-vector kernel obstruction](wall/bracket18/) in the span of bracket substitutions at eighteen gauge letters |
| 2 | [Remove the two-vector kernel obstruction](wall/lower19/) at nineteen letters |
| 3 | Remove the one-vector kernel obstruction at twenty letters |
| 4 | Remove the scalar kernel obstruction at twenty-one letters |
| 5 | Complete the exceptional lift and remove the eighth wall defect with the induced bulk and ninth-order changes |
| 6 | Construct a closed formal lift of the reflection-even pure restriction at nine through the required vector range |
| 7 | Lift the coupled two-spinor equation at nine through two vectors, in every grade used by the contact |
| 8 | Extend the same lift through five vectors |
| 9 | Extend it through six vectors |
| 10 | Prove formal closure of the joint insertion through seven vectors, retaining every internal colour |

### The twenty- and twenty-one-letter kernel tests

Keep the endpoints 39.52, 39.53 and 39.54. For each of the last two letter counts the following five tests together contribute 0.01, in steps of 0.002. Use the [additional positive types](wall/minimal/README.md#relation-quotients-and-remaining-tests) after removing the earlier comparisons, 57 at twenty letters and 39 at twenty-one. Each calculation must cover the entire indicated support. The [one-vector shear proof](wall/sixshear/) handles five of the 57 independently of colour multiplicity, leaving 52 for the cyclic calculations. A joint proof may establish several tests at once. Finish the twenty-letter test before adding credit for twenty-one.

| Test | Requirement on the specified support |
|---|---|
| 1 | Prove the action bounds and injectivity on the bare $(5,5,5)$ factor by the [three-row projection](wall/three21/) |
| 2 | Separate both bare two-row factors $(6,6),(10,4)$ by formal cyclic projections, including all substitutions and the action quotients |
| 3 | In an actual relation remove all contributions with at least eighteen initial slots modulo the nineteen-letter relation |
| 4 | Remove the mixed tetrahedron and double octic modulo the seventeen-letter relation and show that the remaining formal restriction vanishes |
| 5 | Separate the remaining products, including external metrics and any overlaps of lower signatures, and prove the integrated kernel vanishing on the full support |

At twenty-one the [twenty-slot test](wall/first21/) forms part of test 3. The nonzero [lower projection](wall/lower66/) is available in test 2. Neither gives credit for an incomplete test.

### Intermediate progress from 40 to 41

Keep the eleven-field-strength endpoint fixed. Each of the following results contributes 0.1 toward the same simultaneous equation. Use one choice of the lower terms throughout, carrying all induced changes. A direct solution earns the remaining balance without counting the auxiliary steps twice.

| Test | Required proof |
|---|---|
| 1 | Reduce the eleventh bulk and wall identities through six vectors, remove the one- and three-vector bulk terms, and exclude all unretained bulk inputs there |
| 2 | Remove the actual reflection-odd pure restriction at nine and obtain a compatible closed formal pair in every Clifford grade |
| 3 | Lift the inhomogeneous tenth pure equation for that pair through seven vectors, retaining its formal source |
| 4 | Establish the tenth two-spinor kernel comparison in the grades seen by the hexagon, including the outgoing equation through six vectors |
| 5 | Control the four-spinor coefficient at nine in the tenth-order source, including compatibility with the spinor bracket |
| 6 | Obtain a closed formal lift of the combined lower insertion at eleven through six vectors with the same lower data |
| 7 | Remove the degree-twenty-seven trace error for this lift through five vectors |
| 8 | Prove exactness of its eleven-metric projection in that range |
| 9 | Produce a simultaneous auxiliary bulk solution through determinant eleven and power twelve |
| 10 | Match the common physical coefficients and solve the eleven-field-strength equation |

### The four-spinor source from 40.4 to 40.5

Test 5 contributes at most 0.1. The ten steps below divide it into hundredths. Each is a joint assertion for the same lower fields, allowing changes with their full induced terms. A direct proof of the source comparison completes the test. A restriction on test configurations or an unproved formal lift earns no credit.

| Check | Required proof |
|---|---|
| 1 | Remove the pure and two-spinor coefficients at nine through four vectors, including the single-triple coupling and the terms with several paths |
| 2 | Determine the order-one operation on four spinors, including the formal Jacobi and chirality terms in the two-spinor output |
| 3 | Resolve the actual homogeneous four-spinor coefficient at zero vectors for this operation |
| 4 | Extend the same comparison through one vector |
| 5 | Extend through two vectors |
| 6 | Extend through three vectors |
| 7 | Extend through four vectors |
| 8 | Control the source in vector degree five, with the bracket substitution on the lower pair |
| 9 | Include the outgoing equation in vector degree six |
| 10 | Construct the required formal source and verify both identities in [the two-spinor comparison](wall/eleven.md#the-two-spinor-comparison-and-the-missing-term) |

### The scalar four-spinor coefficient from 40.42 to 40.43

Keep the zero-vector endpoint of check 3. Eliminate the fourth spinor momentum by parts. Each of the following ten successive ranges of total order on the other three momenta contributes 0.001 once the **entire** range is removed, or its contribution to the operation is resolved. Keep all induced terms at lower orders and higher vector degrees. The last step requires the full scalar assertion. A direct comparison earns the balance once.

| Step | Relative orders, descending |
|---|---|
| 1 | [27](wall/paths/four-spin/top.md) |
| 2 | [26](wall/paths/four-spin/axis.md) |
| 3 | [25](wall/paths/four-spin/mixed.md) |
| 4 | [24 through 22](wall/paths/four-spin/bundle.md) |
| 5 | [21 through 19](wall/paths/four-spin/bundle.md) |
| 6 | [18 through 15](wall/paths/four-spin/bundle.md) |
| 7 | [14 through 10](wall/paths/four-spin/bundle.md) |
| 8 | [9 through 5](wall/paths/four-spin/descent.md) |
| 9 | [4 through 1](wall/paths/four-spin/descent.md) |
| 10 | [0 and the joint scalar comparison](wall/paths/four-spin/lattice.md#the-actual-scalar) |

### The one-vector coefficient from 40.43 to 40.44

Keep check 4 of the four-spinor source fixed. The following ten tests contribute 0.001 each. For the middle tests use the [gauge cohomology sheaves](wall/paths/four-spin/descent.md#the-section-of-the-gauge-cohomology-sheaf) on the projective line and the [separated current calculation](wall/paths/four-spin/axis-local.md). Work on arbitrary jets, including classes supported at a root. A direct proof for one vector with all induced terms earns the balance once.

| Test | Required proof |
|---:|---|
| 1 | Lift the one-vector cocycle with its bracket compatibility on quadratics after removing the scalar |
| 2 | On the degree-eighteen sheaf, remove one-vector transport with at most one kind of current |
| 3 | Remove the mixed terms with one fourth trace on that sheaf |
| 4 | Remove the mixed terms with two fourth traces |
| 5 | Remove the mixed terms with at least three fourth traces |
| 6 | Obtain a global primitive on its sections, including at the six exceptional lines |
| 7 | Determine the actual cycle filtration of the degree-seventeen first sheaf cohomology through the outgoing equation |
| 8 | Lift bracket compatibility through any extra relations in that filtration |
| 9 | Solve the resulting one-vector equation in the first sheaf cohomology |
| 10 | Return to the physical one-vector coefficient with the lower restrictions fixed and verify the induced contact equations at this degree |

### The two-vector coefficient from 40.44 to 40.45

Keep check 5 fixed. Each test contributes 0.001. Use the same lower solution, preserving every induced term. A proof of the two-vector assertion earns the balance once.

| Test | Required proof |
|---:|---|
| 1 | Establish detection and the outgoing condition for relative degree two on quadratic fields |
| 2 | Lift the actual two-vector coefficient with its outgoing condition |
| 3 | Control the first sheaf cohomology in gauge degree sixteen, including the comparison of the current filtration on the outgoing condition |
| 4 | Prove the rank-four stabilizer bounds needed on the separated current modules |
| 5 | Solve the first sheaf cohomology equation on those modules with all current orders |
| 6 | On the degree-seventeen cohomology sheaf remove the local terms with at most two fourth traces and a two-form |
| 7 | Resolve the remaining mixed terms at every stalk, including the single-axis torsion |
| 8 | Treat the terms without two-forms, including derivatives and the physical projection |
| 9 | Prove global exactness on sections, including any gluing class of the one-vector primitives |
| 10 | Recover the actual two-vector primitive with the lower equations fixed and verify the induced contacts |

### The four-vector coefficient from 40.46 to 40.47

Keep check 7 fixed. Use a single solution of the lower equations throughout. Each test contributes 0.001. A direct proof including the source and the corresponding contacts earns the balance once.

| Test | Required proof |
|---:|---|
| 1 | Classify the two-spinor inputs to the outgoing four-vector equation, resolving the terms with several odd marks |
| 2 | Compute their bracket on the actual four-spinor gauge page, including all metric and fourth-trace variations |
| 3 | Lift the outgoing restriction and compare the source with the lift in every required type |
| 4 | Remove the physical torsion-free section terms, including the linear-field contribution |
| 5 | Resolve the torsion on sections and its possible interaction with the source |
| 6 | Solve the first sheaf cohomology equation with at most four current factors |
| 7 | Extend to five factors |
| 8 | Extend to six factors, including its sourced coefficient |
| 9 | Remove the remaining higher Taylor orders with the source present |
| 10 | Return to actual four-spinor fields, retain all changes and establish the two contact identities through four vectors |

### Intermediate progress from 45 to 65

Keep the original twenty points for uniform control of all higher obstructions. At order $k\ge7$ use the absolute obstruction in degree $2k+9$ and principal weight $10k-15$ of $E(5|10)$. It concerns the sum of the insertions. No credit is assigned for merely writing a linear test or counting possible dimensions.

Four points pay for unrestricted solutions through orders seven, eight, nine and ten, one per additional order. Each requires the full fields with one common lower solution. Within an order use the [finite-cutoff criterion](uniform.md). Each simultaneous positive-jet equation at the successive independent odd counts $1,3,\ldots,2k-1$ earns $1/(k+1)$ of the point. The remaining $1/(k+1)$ requires extension through the last two counts, all Ward identities, regular coupling and the density lift. The lower solution can move if all its equations and induced terms are kept. Direct constructions earn the same total.

Fifteen further points test a uniform proof on the full obstruction at **every** $k\ge7$. On the support route use the constant two-form $f=F_0$ and its first Taylor coefficient $A=F_1$. The [pencil classification](../curvature-coupling/fourth-order/pencils/#the-filtration) distinguishes the common-factor type $A=dz\wedge dR$, with transverse rank the rank of the quadratic $R$ on $z=0$. The map rank counts independent values of $A$. The tests concern removal in the absolute complex with support, including all higher Taylor jets. Vanishing only on the ordinary completion at a point, on a single fibre or on a restricted family of inputs does not suffice.

| Points | Uniform requirement |
|---:|---|
| 1 | Remove the whole complement of $f=0$ in the obstruction degree and the preceding degree, so the supported group maps isomorphically onto the absolute obstruction group |
| 1 | Remove the open nondegenerate common-factor stratum, including the supported classes and the linear-field differential |
| 1 | Remove the invertible three-space pencils |
| 2 | Remove both transverse-rank-three strata, one point each for map ranks four and three |
| 2 | Remove the mixed transverse-rank-two stratum, of map rank three |
| 2 | Remove the remaining transverse-rank-two stratum, of map rank two |
| 1 | Remove all remaining nonzero first jets, including any intersections of the two pencil descriptions |
| 5 | Resolve the full contribution at $f=A=0$, including higher jets and connecting morphisms |

The support tests are additive when the corresponding strata are removed by exact support sequences or a common filtration. A class-specific argument must account for any choices where it passes between strata. The final point requires a proof that the full obstruction vanishes with compatible lower choices at every order, including any extension problems. A uniform solution by a different method earns the balance of the twenty points once. No point from the subsequent formal construction, scale or symmetry requirements is included here.

### Inside the point for transverse rank three and map rank four

Keep the one point and the original uniform endpoint. After the nondegenerate calculation use [the injection into the regular frame](mixed-gluing.md), in absolute degree $T+12$ for every $T=2k-3$ with $k\ge7$. The number $n$ of scalar exterior coordinates is counted **after** passing to frame cohomology. It is distinct from the determinant order and the number of field strengths. The scalar differential preserves the sum of exterior count and excess. Thus one can test one count at a time in all the frame degrees in the [table](mixed-low.md).

Each of $n=0,1,2,3,4,5,6,7,8$ contributes 0.1 for elimination at every order, and the last 0.1 requires all larger counts and the full assertion on the open. Vanishing on the image from global absolute support suffices, since it covers every possible physical class with the same lower choices. An argument for an individual class must cover the physical class with common lower choices. A relative-image calculation alone earns no credit here. Any direct proof earns the same point once.

### Inside the five points at the zero pencil

Keep the five-point endpoint. Let $Z_r$ impose $F_0=\cdots=F_r=0$ and $I_r$ be the image of its supported cohomology in the absolute obstruction group, at the same degree and weight as above. The images are decreasing. On passing from $Z_{r-1}$ to $Z_r$ the test is the image in $I_{r-1}/I_r$. Thus the incoming maps in the [support sequence](origin/) are allowed. A nonzero class on a stratum alone does not establish a nonzero obstruction.

At each order let $r(k)$ be the first jet order for which the common-factor family in [the commuting calculation](zero-first/deep.md) has at least $3(2k+4)-2$ directions. This is the point where the action count permits at most one form and leaves at most one unused action on the remaining slots. Use these five tests of one point each, all uniform over $k\ge7$.

| Test | Required vanishing in the ordinary obstruction group |
|---|---|
| Terminal support | $I_{r(k)}=0$, including the possible last one-form term |
| First nonzero quadratic jet | The obstruction in $I_1/I_2$ |
| First nonzero cubic jet | The obstruction in $I_2/I_3$ where $r(k)\ge3$ |
| First nonzero quartic jet | The obstruction in $I_3/I_4$ where $r(k)\ge4$ |
| All intervening higher jets | The obstructions in $I_{r-1}/I_r$ for every $5\le r\le r(k)$ |

One may prove a whole quotient zero or remove the actual class with simultaneous choices. For a class-specific test one must have placed the class in its numerator. These tests telescope to removal of the contribution from $Z_1$. No credit is assigned here for reducing the size of a complex, exhibiting a finite test or changing the order of the supports.

### Finer tests on the higher obstruction

Keep each interval above fixed. For the invertible three-space pencils, for each scalar exterior count on the rank-four open, and for the first nonzero quadratic jet, reserve a tenth of the corresponding credit for each of $k=7,8,9,10$ and the remaining six tenths for every $k\ge11$ together. This subdivides only the corresponding open tests. The one-point tests for complete orders seven through ten still require the actual positive-jet equations, their extensions and the full lifts. Any direct proof earns each endpoint once.

* For each order range on the invertible open use the three successive restrictions to the nonresonant distinct spectra (40 percent), the remaining distinct spectra (30 percent) and the entire open including repeated eigenvalues (30 percent). Use the finite resonance cutoff in the [comparison](origin/generic.md), with scale and ordering immaterial. The second test requires every distinct spectrum. Each restriction concerns the image of the absolute class, with support, gluing, and all Taylor jets.
* For each exterior count through eight on the rank-four open, use the [frame degrees](mixed-low.md). When there are three degrees, assign 40 percent to the smallest and 30 percent to each other degree. Test the entire absolute kernel of regular-to-punctured restriction in that component, its image from global support, or the physical class with the same choices. Use [the intrinsic frame projections](mixed-frame-image.md). The final group of counts requires the whole tail.
* For the quadratic jet split the test equally between the two regular loci together and their complement. One quarter is for [regular common factors](quadratic/common.md), one quarter for [regular pencils of quadrics](quadratic/adjoint.md), and one half for the full remaining image. On either regular locus the test is zero restriction from global simultaneous support at $F_0=F_1=0$. A relative calculation or a generic fibre does not suffice. The two opens are disjoint. In the diagonal coordinates of the second the coefficient of $x_i x_j$ for $i<j$ is $(\lambda_j-\lambda_i)\,dx_i\wedge dx_j$ with distinct eigenvalues $\lambda_i$, giving all ten two-form directions. A common linear factor permits at most four. The last half requires the entire quotient $I_1/I_2$.

### Scalar exterior count two at map rank four from order eleven

Of the $0.1$ for all orders, $0.04$ is assigned through order ten. Keep the remaining $0.06$ and use the same subdivision as on invertible pencils. Each of $k=11,12,13,14$ contributes $0.006$, and every $k\ge15$ together contributes $0.036$. Thus at each of the four individual orders the three frame degrees $0,12,16$ contribute $0.0024,0.0018,0.0018$ respectively. The same absolute kernel, global image or simultaneous physical restriction is required in each component. A uniform calculation receives the outstanding balance once.

### Scalar exterior count six at map rank four from order eleven

Keep the same absolute test and the $0.06$ balance from order eleven. Apply the subdivision for invertible pencils to this balance. Give $0.006$ per order at $11\le k\le14$, $0.0036$ at $15\le k\le18$, $0.00216$ at $19\le k\le22$, and $0.01296$ for the whole range $k\ge23$. Each allocation is split between frame degrees $0,12,16$ in shares $40,30,30$ percent. Thus $4(0.006+0.0036+0.00216)+0.01296=0.06$. Require the full global image in a given component, its absolute kernel or the simultaneous physical restriction as above.

### Finer tests on invertible pencils from order eleven

Keep the remaining $0.6$ and the uniform endpoint. Assign $0.06$ at each of $k=11,12,13,14$ and $0.36$ for every $k\ge15$ together. Keep the same successive tests of the global supported image. For a single order these give $0.024$ for all nonresonant distinct spectra, $0.018$ for completing every distinct spectrum and $0.018$ for the entire open including collisions. At $k\ge15$ the corresponding amounts are $0.144,0.108,0.108$. The lower-coefficient and gluing requirements are unchanged.

### Invertible pencils from order fifteen

Keep the last $0.36$ of the point. As before assign a tenth to each of the next four orders and six tenths to the uniform tail. Each of $k=15,16,17,18$ now has $0.036$, split into $0.0144,0.0108,0.0108$ for the same three successive restrictions. The last $0.216$ requires the corresponding restrictions for every $k\ge19$. Proving a bound on resonant spectra alone gives no credit for the second restriction.

Within the $0.0144$ for the nonresonant open at order eighteen keep four tests of $0.0036$ each on the [toric components](origin/toric.md) of the global image. Test every $h\ge2$ together, $h=1$, the kernel of the $R=1$ projection on the scalar image, and the full scalar image with the joint conclusion on the open. Here $h$ counts nonlinear normal vector ghosts and $R$ is the total normal index. In the $h=1$ test divide the credit equally between vanishing of the kernel of its $R=3$ projection and vanishing of the whole component. Kernel vanishing requires injectivity on every global input in all frames. The last scalar test requires all the preceding tests. A full proof earns this balance once.

### Invertible pencils from order nineteen

Preserve the $0.216$ endpoint. As in the two preceding subdivisions give $0.0216$ for each of $k=19,20,21,22$ and $0.1296$ for all $k\ge23$. At each individual order require the same three successive restrictions, worth $0.00864,0.00648,0.00648$. For the nonresonant test assign $0.00216$ each for vanishing of the whole scalar image, all $h\ge2$ together, the kernel on $h=1$ of projection to $R=3$, and the entire $h=1$ component with completion on the nonresonant open. The first three tests may be checked independently on the same global inputs in all frames. Require the supported comparison including all higher jets. A direct construction receives the balance once.

### Invertible pencils from order twenty-three

Keep $0.1296$ for the same open tests from order twenty-three on. Each of orders $23,24,25,26$ has $0.01296$, divided into $0.005184,0.003888,0.003888$ for the three successive restrictions. Use the same four nonresonant tests at $0.001296$ each. The remaining $0.07776$ requires the corresponding uniform results at every $k\ge27$. All tests require the global image with all jets and descent.

### The first physical equation at seventh order

Keep the $1/8$ point for the first unrestricted equation. On the [two-gauge route](odd/retained.md#the-remaining-comparison-at-the-two-ends) use the same pair of interactions and quotient by alternating currents. Let $r$ count the remaining two-form slots. There are two subspaces to test. One is the quotient by **all** currents. The other is the image of currents modulo the alternating ones. At fixed $r$ the leading differential is Lie transport. The gravitational substitution decreases $r$ by one.

Reserve $0.05$ for each subspace. Within either one, $0.01$ is for removing every term down through $r=4$, $0.01$ each for $r=3,2,1$ and $0.01$ for the full corresponding test including $r=0$. The current quotient at zero is empty, so the last current step requires the full simultaneous comparison. Each step requires a solution for the actual difference with every induced change, or exactness for all inputs to that step. In the current subspace one can first remove the terms above the largest remaining noncurrent count. To descend further one must account for the mixed source. The remaining $0.025$ requires a vector primitive with the right defect, returning to the bulk and solving the first equation. A direct solution earns $0.125$ once. No other seventh-order equation is credited by this subdivision.

### The second physical equation at seventh order

Keep $1/8$ for the three-field-strength equation, with the first equation fixed up to simultaneous changes. Write $p_\pm$ for the two potential momenta in the [changed quadratic coefficient](odd/retained.md#the-first-physical-equation) and $d$ for the degree in $(p_+-p_-)/2$ after imposing total momentum conservation. Use ten descending steps of $0.010$ each. The first removes all $d\ge10$, the following nine remove $d=9,8,\ldots,1$ in succession. Each step requires an actual representative of the closed quadratic coefficient by a $d_0$ boundary change, with the pure-vector coefficient still zero and all induced higher changes retained. A simultaneous reduction can remove several degrees at once. The last $0.025$ requires the second physical equation with the same first primitive or its induced change. A direct solution receives the balance of $0.125$ once. The five-field-strength equation is separate.

For $d=5$ keep $0.010$ and use the [pairing filtration](odd/slab/relative/five/) of the degree-five symbol. Give $0.002$ at each successive $r=5,4,3,2$ for reducing the same closed coefficient to its projection modulo $F_r$ with a prescribed lift, allowing no further independent class in $F_r$. Each step requires retaining all terms forced by the lower counts and the full generator change. Reserve $0.002$ for $r=1$ and the full reduction to $d\le4$. A direct degree-five primitive earns this balance once.

Within the final $0.002$ at $d=5$, reserve $0.0005$ for a reduction to five specified scalar wave evaluations or fewer, with a choice of boundary eliminating every independent term outside their joint image. The reduction must give a representative for the actual closed coefficient including all lower terms. A dimension estimate alone earns nothing. For a joint image detected by five evaluations, assign $0.0003$ for each successive decrease of its upper dimension from five to zero, by lifting the same coefficient through the remaining pairing equations, the lower relative degrees or the Ward equations. At zero require the full reduction to $d\le4$. This keeps $0.0005+5\cdot0.0003=0.002$. A direct primitive earns the same balance once.

For $d=4$ keep $0.010$. After the preceding degrees have been removed, assign $0.002$ each for eliminating all independent ambiguity at primary count at least three, then at two, and at zero after fixing or bounding the one-pairing class. Require an actual representative with the same lower solution, allowing a prescribed lift of any unresolved projection. Reserve $0.002$ for eliminating the last one-pairing class and $0.002$ for the joint primitive and reduction to $d\le3$. If a class at zero can couple into a nonzero one-pairing group, an argument at zero must include the connecting map or prove exactness of that whole quotient. The last two steps may be simultaneous. These steps do not credit isolated ranks before the degree-five reduction.

For $d=3$ keep $0.010$. After removing degree four, use the counts of nonzero $k(v_i)$ from [the pairing filtration](odd/slab/relative/pairings.md). Reserve $0.001$ for the entire last subcomplex at three or more pairings, $0.002$ for two pairings, $0.003$ for one, $0.002$ for zero, and $0.002$ for lifting the resulting primitive and reducing to $d\le2$. As at degree five, use a section on the image of cycles to retain the forced terms. If a component survives a quotient, its coupling to later equations must be included. No separate rank estimate earns credit. A direct solution earns $0.010$ once.

For the $0.003$ at one pairing, count [additional marked polarizations](odd/slab/relative/three/branch/) outside the common kernel of the three covectors among the nonprimary slots. Give $0.001$ for the entire subcomplex at three or more additional marks, $0.001$ for extending through two, and $0.001$ for the remaining counts together with completion at one pairing. Each test requires removal of the independent term by a primitive for the same closed coefficient. Include the lift through $F_2$, the lower relative degrees and the full power-fourteen change. A direct primitive earns the balance once.

For $d=2$ keep $0.010$. The leading symbol is determined by its value at a square of a decomposable two-form $k\wedge u$. Use $W=\ker k\cap\ker u$. After the full degree-three reduction, give $0.001$ for removing the restriction with all vector polarizations in $W$, then $0.001$ for each extension to at most one, two, three and four polarizations outside $W$. Reserve $0.002$ for removing the full symbol including every remaining polarization, and $0.003$ for the [two-momentum lift](odd/slab/relative/four/lift.md#relative-degrees-two-and-one) and reduction to $d\le1$. At each step subtract an unrestricted polynomial primitive on the specified tests, with the previous tests still zero, and keep the induced changes on every other input and at power fourteen. Test ranks alone earn no credit. A direct reduction earns the same $0.010$ once.

### The fifth physical equation at seventh order

Keep $0.125$ for nine field strengths, with all four earlier equations and every induced term. Use five successive tests of $0.025$ each in the [eleventh wall identity](wall/eleven-nine.md).

1. Establish the actual eleventh equations through nine vectors, including the lower bulk insertions, the inhomogeneous formal tenth pure equation through eleven and a compatible four-spinor source through ten.
2. Solve the inhomogeneous tenth two-spinor equation through nine, including the outgoing condition through ten and compatibility with the actual representatives.
3. Obtain a closed formal joint insertion and remove its degree-twenty-seven trace error through nine, before projecting any trace.
4. Prove exactness on ten metric currents and solve the seven-vector bulk equation at determinant eleven with these choices.
5. Solve the nine-vector equation, match the physical branch and obtain the simultaneous ninth-field-strength equation including all three odd flows.

A direct solution earns the balance once. The last test includes any necessary changes of lower representatives. The pure odd square calculation alone does not solve this equation.

### Inside the ten-current projection at determinant eleven

Keep the $0.025$ of test 4. Use five steps of $0.005$ with the same lower representatives, all their metric completions and all changes induced in the two following defects. A direct solution completes this interval once. No dimension bound alone earns credit.

1. Eliminate the ninth pure term with one fourth trace and six metric currents, its five-vector triple and the corresponding four-vector bracket coefficient, or resolve their full contribution to the projection.
2. Eliminate the five-vector quintuple with five metric currents together with its bracket coefficient and all homogeneous four-vector exterior coefficients without a fourth trace, or resolve their full contribution.
3. Remove the projected direct second contact and the projected pure terms except any coupled fourth-trace cuts. Retain the pure source of the spinor equation and the change in the bulk.
4. Reduce the full inhomogeneous spinor equation through seven to the surviving exterior paths, with all discarded contributions to the ten-current contact proved exact.
5. Resolve the coupled terms, obtain the projected primitive and solve the seven-vector bulk equation.

### Inside the nine-current projection at determinant eleven

Keep the $0.025$ of test 5. Use five successive tests of $0.005$ each. The same tenth pair must work throughout, up to changes with every induced term included. A direct solution earns the balance once. A list of possible sources or a rank bound alone earns nothing.

1. Resolve the projected homogeneous tenth-pair ambiguity once the pure metric components through seven factors have been fixed. Include the Clifford cutoff, the last symbol and both coupled cuts through nine vectors.
2. Resolve the contributions from two or more fourth traces in the pure input through six vectors and the associated products of two marked spinor bilinears. Include the mixed triple and quintuple, old-current cuts and metric completions.
3. Resolve the remaining single marks through eight vectors, both direct theta candidates and the inhomogeneous six-vector triple. Include the change of the pure metric component at seven factors and its effect on the bulk.
4. Resolve all higher paired residues and nine-vector marks. Prove exactness of the full projection through nine with one compatible choice of representatives.
5. Remove $R_{11,9}$ and solve the simultaneous physical equation at nine field strengths. Include the gravitational substitutions, lower changes and all three odd flows at power fourteen.

### The sixth physical equation at seventh order

Keep $0.125$ for eleven field strengths. The [fifth equation](odd/through-nine.md) and all preceding choices must hold simultaneously, including every induced correction. On the determinant-twelve route assign five tests of $0.025$.

1. Obtain the actual determinant-twelve identity through seven vectors. Resolve all lower defect contributions, cutoffs and insertions, with the same representatives that solve the five preceding physical equations.
2. Lift the differentiated insertion identities through the necessary spinor counts with all finite-colour corrections, including the higher contact on the ninth input.
3. Construct the closed formal pure insertion at twelve and remove its integrated trace error through seven vectors with these lifts.
4. Remove all higher metric projections needed for the eleven-current equation, and solve the lower-vector bulk equations at determinant twelve.
5. Solve the seven-vector equation there and recover the simultaneous physical coefficient at eleven field strengths, including all changes at power fourteen.

A direct proof of the physical equation earns the balance once. Tests 2 and 3 require the actual inhomogeneous equations. A kernel calculation without the corresponding lift earns no separate credit.

### The three derivatives in the sixth equation

Keep the $0.025$ of test 2. Use the following five parts of $0.005$ each, or a direct proof of the entire lift. In each part the cutoff refers to **output** vectors. Keep any additional input needed by the trees.

1. Prove the pure third-derivative identity through seven on a representative of the actual ninth defect, including the Jacobi Hessian, the positive-order defects and the possible chiral volume products.
2. Match the tenth pure and two-spinor lifts to that representative, including the discrepancy at seven and the induced eleventh pure equation with all lower bulk terms.
3. Establish the formal two-spinor identity for the second derivative with the required higher spinor inputs. Include all differentiated bracket terms and the contribution of the six-spinor part of the ninth defect.
4. Lift the actual tenth four-spinor insertion with its inhomogeneous differential on the required range. Keep its two successive contractions compatible.
5. Obtain the simultaneous two-spinor equation and the pure differentiated identity at twelve on the same choices through the range needed for the metric comparison. Any remaining endpoint terms must have an explicit compatible correction.

The [actual identity](wall/twelve.md) alone does not give these formal equations. Separate homogeneous kernel and support calculations carry no points.

### Inside the second derivative on two spinors

Keep $0.005$ for part 3. On the signed Clifford calculation use these successive tests.

1. Give $0.001$ for removing the actual reflection-odd tenth pure input through seven, keeping its variation and the induced eleventh and twelfth terms. Include the first omitted row in the tree.
2. Give $0.001$ for handling the actual six-spinor input in both successive contacts and the order-zero Jacobi Hessian, with the same lower choice.
3. Give $0.003$ for the formal identity on two spinors, with all remaining Hessians, the chiral contribution, the contraction on the four-spinor source and the comparison to the actual equation. Retain any change needed on the eighth input and any effect of the discarded Clifford grades for the next lift.

A direct identity earns the balance once. An isolated rank or trace bound earns nothing. The primitive of the tenth four-spinor coefficient and the simultaneous equation are parts 4 and 5 above.

### The four-spinor contact at ten

Keep $0.005$ for part 4. The [second source](wall/paths/four-spin/second-source.md) fixes the right side $\Gamma$. Its closure was counted in part 3. Use five steps of $0.001$ on the lift.

1. Obtain a common tenth pair solving the equation in **every** Clifford degree through seven. Retain the two effects at eight, the odd pure term and the paired difference. Account for their contribution to the four-spinor tree.
2. Lift the required inhomogeneous four-spinor source, including the chiral Hessian, with its full differential and the prescribed contraction $\Gamma$.
3. Solve that lifted equation for an antecedent of the **actual** tenth four-spinor coefficient up to a simultaneous wall boundary. Retain any local errors in passing to the paired contraction.
4. Make the contraction differential and the second contraction hold on that antecedent through six, retaining the outgoing equation.
5. Complete the lift through seven with the same evaluation and both contraction identities, including the outgoing corrections needed for that range.

A direct lift through seven earns the balance once. The estimates for the homogeneous cone and for local sections do not on their own change the score.

### The inhomogeneous four-spinor source

Keep the endpoints $50.044660$ and $50.045660$ for step 2 of the
preceding lift. Use five tests of $0.0002$ with the same lower
solution and every induced change. A direct construction earns
the balance once.

1. Reduce the actual six-spinor equation to a homogeneous one through five vectors and a free source supported only at six through seven. Resolve the lower mixed products including their metric completions and the induced contacts.
2. Construct the lifted ordinary four-spinor source with its full differential through seven, retaining the six-to-four right hand side and both Jacobi terms.
3. Realize the prescribed contraction on the ordinary source including the chiral Hessian and the paired correction in the lowering tree.
4. Include the actual six-spinor coefficient, cancel its uncontracted differential and preserve the prescribed contraction through seven.
5. Supply the outgoing equation and all local residue conditions needed for a single source on this range.

A conditional comparison, an isolated rank or a vanishing of two successive contractions with the first differential still unspecified receives no separate credit.

### The seventh physical equation at seventh order

Keep the $0.125$ interval from $50.128660$ to $50.253660$ for thirteen field strengths if no other test changes. At determinant thirteen use the following five parts. Keep the six preceding equations and every induced change on one representative.

| Credit | Requirement |
|---:|---|
| 0.025 | Solve the first two bulk equations, match the last lower-order coefficient and establish the actual wall equation through the outgoing sixth vector, including every lower insertion |
| 0.025 | Resolve the pure evaluation error in that equation, including the scalar, all positive vector counts required and the outgoing identity |
| 0.025 | Give compatible lifts or explicit corrections for all internal spinor insertions on the actual lower representatives |
| 0.025 | Prove exactness of the corrected thirteen-current contact with the same lower choices |
| 0.025 | Solve the five-vector bulk equation and the simultaneous physical equation with all induced terms at power fourteen |

A direct solution earns the balance once. A conditional implication, a list of types or numerical evidence alone earns no credit. The separate $0.125$ for completing the seventh order still requires the two terminal counts, Ward equations, regular coupling and full fields.

### Direct bulk test for the same seventh equation

The interval $50.178660$ to $50.203660$ can also be tested on the
[physical coefficient](constant-slots/). In the expansion with
$F\mapsto F+tf$ for an arbitrary constant two-form $f$, write $I_s$
for the coefficient of $t^s$. Retain the same lower solution, all six
solved equations and all induced changes. Split this interval into ten
equal parts of $0.0025$.

* Successively remove the coefficients of $C_{13}$ at $s=12,11,\ldots,4$
  on unrestricted polynomial jets. Each removal must preserve every
  higher zero and exhibit the actual change of representative or prove
  that the coefficient already vanishes.
* Lift the remaining terms through cubic degree and prove the physical
  equation on this representative. A solution earns the remaining
  balance through $50.253660$ once.

The direct and wall calculations share the interval. Take the greater
verified progress, never their sum. Tests on the lowering complex alone
and conditional implications receive no separate credit.

### Inside the two points for transverse rank two and map rank three

Keep the same order split as for transverse rank three. Each of $k=7,8,9,10$ carries $0.2$ and the uniform tail $k\ge11$ carries $1.2$. On the [mixed orbit](../curvature-coupling/fourth-order/pencils/TWO-MIXED.md#the-orbit) take the two radical coordinates $y,t$ so the mixed term is $zy$. The distinguished direction in this plane is the kernel of the mixed functional, spanned by $\partial_t$. After removing the first-jet tangent variations, let $P_3$ be the binary cubic in the potential, homogeneous in $y,t$. The rank of the quadratic $\partial_t P_3$ is intrinsic under the remaining linear changes.

Divide each amount into four equal successive tests. Each requires a single supported lift off the union tested so far, allowing changes of representatives with their induced corrections. Include all higher jets and all connecting maps. When $k=7$ each step is worth $0.05$.

| Test | Additional cases of the same restriction |
|---|---|
| 1 | $\partial_t P_3$ of rank two |
| 2 | $\partial_t P_3$ of rank one |
| 3 | $\partial_t P_3=0$, $P_3\ne0$ |
| 4 | $P_3=0$ and completion on the whole orbit |

An argument for the entire image suffices. A proof independent of this decomposition receives the same total once.

### The rank-one binary derivative at seventh order

Preserve the $0.05$ of test 2. With $P_3=ay^3+by^2t+cyt^2+dt^3$ write $I=c^2-3bd$ and $J=2c^3-9bcd+27ad^2$ for this binary calculation. Give $0.025$ for a common supported lift excluding the **union** of $I\ne0$ and $J\ne0$. Give $0.025$ for the whole second test including $c=d=0,b\ne0$. For $I=0,d\ne0$ the excluded cubics with $J=0$ are cubes of a linear polynomial. Their derivative still has rank one, so that last step includes these nonzero cubes as well. Separate affine results earn no credit without the common lift.

### The common lift across the two cubic charts

Keep the first $0.025$ of test 2 for a single class on $I\ne0$ or $J\ne0$, with the inclusive meaning of or. The [two affine restrictions](quadratic/mixed-simple.md) have no separate credit. Use the connecting class in degree one of the cover, in the absolute complex. Reserve $0.005$ for removing every component involving the degree-nine generator by a single change of the supported lift, $0.005$ for removing the remaining degree-seven component with that lift, and $0.015$ for the last component and the resulting support off the union. A calculation on one chart or a leading-symbol test alone does not count. A direct common lift receives the balance once. The second $0.025$ and the other endpoints are unchanged.

### The remaining rank-one derivative at seventh order

Keep the remaining $0.025$ of test 2. Reserve $0.0125$ for removing the entire noncube locus with the same support lift, including $c=d=0$, $b\ne0$ and all connecting maps. Reserve the last $0.0125$ for the nonzero cubes with $d\ne0$ and the full restriction to rank at least one. The cases $P_3=ay^3$ belong to the next two tests. As before the criterion concerns the actual obstruction, including all Taylor jets and common choices. A direct solution receives the same balance.

### The noncube locus at seventh order

Keep $0.0125$ for this part of the rank-one derivative. Use the [remaining scalar class](quadratic/mixed-four.md) on the noncubes, including both rotation poles. At the residual support $c=d=0$, $b\ne0$, the [degree equations](quadratic/mixed-trace.md#supported-coefficients) give $1\le k\le25$ higher factors and signed deviation degree $k-r-s-u\ge-7$. Here $k$ counts higher factors, independently of perturbative order. Indeed at $k=0$ the equations would require $2r+s+3u=31$, impossible for $r+s+u\le7$ and $u\le2$.

Use $0.0004$ for each of the first five successive degrees $-7,-6,-5,-4,-3$. After those five reductions use $0.0004$ for each successive higher-factor count $1,\ldots,25$ in the remaining class. Each step requires a representative with the preceding terms still removed. In particular a count must include all remaining degrees, both rotation poles and changes from all earlier eliminations. Reserve $0.0005$ for the resulting single absolute lift off the entire noncube locus. This totals $0.002+0.010+0.0005=0.0125$. A direct lift earns the balance once. The other $0.0125$ still requires the nonzero cubes with $d\ne0$ and the joint result.

For three factors the remaining deviation degrees are $-2,-1,0$, since $r,s,u$ are positive. Retain the $0.0004$ endpoint. Give $0.0001$ for removing degree $-2$ at both poles, $0.0001$ for each rotation pole at degree $-1$ in descending pole order, then $0.0001$ for degree zero and the entire three-factor test. The changes to every higher factor count must be retained throughout.

### Inside the point for transverse rank three and map rank three

As on the invertible pencil open, reserve $0.1$ at each of $k=7,8,9,10$ and $0.6$ for all higher orders together. In the frame $F_1=dz\wedge dq$, with $q$ half the sum of the squares of the three transverse coordinates, restrict $F_2$ to the kernel of $F_1$. Use $y,z$ there, with $dz$ the common factor. Write the restriction as $(a y^2+bzy+c z^2)\,dz\wedge dy$. The allowed changes preserve the $y$ axis and hence the successive opens below.

At each order range use four successive tests of equal credit. Each requires a supported lift of the same absolute class from the complement of the indicated union, including the connecting maps from the preceding opens. A proof for every global input also suffices. The last test requires removal of the entire stratum.

| Test | Open included so far |
|---|---|
| 1 | $b^2-4ac\ne0$ |
| 2 | The preceding open together with $a\ne0$ |
| 3 | $(a,b,c)\ne(0,0,0)$ |
| 4 | Every quadratic jet, including zero |

### Inside the third test at seventh order

Keep the third test worth $0.025$ and the fourth worth a further $0.025$. On the [regular frame](quadratic/regular/puncture.md) the restriction of the same physical residual to the whole transverse-rank-three open is detected with both parameters regular. Use the [closed generators](quadratic/regular/cube.md) in descending degree. The degree-nine projection is already zero and receives no new credit. For test 3 reserve $0.005$ for eliminating the entire degree-seven component in this frame, and $0.005$ for eliminating the degree-five component after projection off the degree-seven and degree-nine generators. These two components may be checked independently with the same lower choice. Each includes every exterior count and every higher jet. The last $0.015$ requires completion of test 3, including the compatible supported lift for the union of opens. A direct proof of test 3 receives its balance once. A proof of vanishing on the whole regular frame with compatible descent completes both tests.

### The last part of the third test at seventh order

Keep $0.015$ for the distinguished double root and its joint lift. After projecting off the three group generators on the same global class, use the fixed complex with $c$ nonzero. Its differential raises scalar exterior count by one. Reserve $0.003$ for eliminating every projected count from ten on, $0.006$ for count two and $0.006$ for count six. Each requires the actual supported restriction or a proof on its whole group. The final increment requires simultaneous choices, descent and the full lift off $c\ne0$. The fourth test and all endpoints are unchanged.

## The equation at registration

Write $g$ for the cubic coupling, $\hbar$ for the loop parameter, $u=\hbar^2$ and $\lambda$ for the coefficient of the five-field curvature interaction $J$. Use the branch with zero one-loop correction. The [class comparison](../curvature-coupling/third-order/comparison.md) requires
$$
\lambda^3=\frac{gu}{14\,155\,776\pi^{10}} .
$$
The action is a series in this calibrated ring. At fixed nonzero $g$ the curvature term has fractional order in $\hbar$. Ordinary integral powers of $\hbar$ with the original classical action have a [separate two-loop obstruction](../curvature-coupling/even-weights/).

With $I$ the tree action, $Q_g=\{I,-\}$ its Batalin–Vilkovisky differential and $\mathcal O_2$ the unrooted two-loop contact, the previous corrections $K,B$ obey
$$
Q_gJ=0,\qquad Q_gK=-\tfrac12\{J,J\},\qquad
Q_gB=\mathcal O_2(I)+\frac{g}{14\,155\,776\pi^{10}}\{J,K\}.
$$

Assign orders one and three to $\lambda$ and $u$. For $I+\lambda J+\lambda^2K-uB-\lambda u C$ the order-four condition is
$$
Q_gC=R_4,\qquad
R_4=\mathcal O'_2(I)J-\{J,B\}
       +\frac{g}{28\,311\,552\pi^{10}}\{K,K\}.
$$
Here the prime inserts $J$ once. The [closed residual](../curvature-coupling/fourth-order/) has twelve inputs. Its potential obstruction is a degree-seventeen continuous cohomology class of the exceptional Lie superalgebra $E(5|10)$ at principal weight 25. A nonzero value on a wave configuration alone cannot show that this class survives.

## Results after registration

**Current subscore 50.188660/100. Last complete order 45/100.** Three full uniform tests and six parts of the map-rank-four test hold at every order $k\ge7$. The [terminal support theorem](zero-first/deep.md) removes the ordinary image from all jets through $r(k)$ vanishing together. In particular at order seven it removes $F_0=F_1=F_2=0$. It leaves $F_2\ne0$ on the zero pencil to be tested. The other two tests concern [the first two strata](origin/). The [punctured calculation](origin/puncture.md) removes the complement of $F_0=0$ in both necessary degrees. The [quadratic curvature transgression](hessian-transgression.md) removes the nondegenerate transverse Hessian in absolute obstruction degree, including the relative candidates starting at order nine. The [first six unrestricted equations at seventh order](odd/through-eleven.md) hold simultaneously at unit coupling. The [degree-fifteen vanishing](odd/sextic/restriction.md) removes the whole auxiliary power-seven interaction. The [third flow](odd/sextic/#the-physical-interaction) cancels every remaining odd square at power fourteen. The [first metric projection](wall/paths/four-spin/ten-bulk.md) solves the seven-vector bulk equation at determinant eleven. The [second projection](wall/paths/four-spin/nine-joint.md) supplies the ninth-field-strength equation. At twelve the [actual insertion equation](wall/twelve.md) holds through eight vectors, and the first two bulk components are removed. The [tenth pair and eleventh pure lift](wall/paths/four-spin/matching.md) now use the same input as the third contact through seven. The [odd tenth coefficient](wall/paths/four-spin/odd-ten.md) has a simultaneous removal through seven. The [six-spinor calculation](wall/paths/four-spin/six-contact.md) gives zero on two successive contractions and controls the order-zero Jacobi Hessian. The [two-spinor source](wall/paths/four-spin/second-source.md) at ten is now closed and annihilated by the next hexagon in the formal quotient through seven. The [common tenth pair](wall/paths/four-spin/high-ten.md) satisfies the full two-spinor equation through seven in **every** Clifford degree. The paired eighth row enters the source through precisely one vector substitution. After [simultaneous reduction](wall/paths/four-spin/six-reduced.md), the six-spinor equation has just four free products at six vectors through seven. The [ordinary four-spinor source](wall/paths/four-spin/ten-principal.md) now has its full lifted differential through seven. After the metric variations its right side is the six-to-four hexagon on those four products. The [corrected contraction](wall/paths/four-spin/contact-match.md) of this ordinary source gives the prescribed two-spinor term through seven, with the chiral Hessian and the paired eighth-row tree. The [six-spinor representative](wall/paths/four-spin/six-transport.md) supplies the opposite differential. The [combined source](wall/paths/four-spin/simultaneous-seven.md) admits an antecedent with the required evaluation and both contractions through six vectors. The [outgoing equation](wall/paths/four-spin/output-eight.md) makes the corrected eleven-current projection of the error transport exact at seven. The [twelfth projection](wall/paths/four-spin/twelve-source.md) and [corrected eleventh projection](wall/paths/four-spin/twelve-joint.md) vanish on common choices. The [three terms at the lowest assignment](wall/paths/four-spin/twelve-low.md#the-leading-projected-contact) cancel only after including the [varied ninth primitive](wall/paths/four-spin/nine-variation.md#the-first-variation). The [two bulk primitives](odd/through-eleven.md#solving-both-equations) include all twelve single gravitational substitutions. The [third change](odd/through-eleven.md#the-odd-interaction-at-power-fourteen) removes the remaining square at eleven. At thirteen the [first two bulk equations and the lower-power match](odd/through-thirteen.md) leave a single five-vector class. The [actual wall identity](wall/thirteen.md) holds through the outgoing sixth vector with all four lower insertions. The [pure evaluation kernel](wall/paths/thirteen/) now has zero homogeneous error through five, using closure through six. The [actual inhomogeneous equation](wall/paths/thirteen/actual.md) leaves the class of the four lower contacts with their forced correction. In the bulk the [highest constant term](constant-slots/) has been removed. The [normal transport calculation](constant-slots/normal/) removes the eleven-constant term by a further polynomial change. The [two frozen waves](constant-slots/ten/) give a polynomial change of the thirteen-field-strength input alone, leaving at most nine constant field strengths in the five-vector class. The [next polynomial change](constant-slots/nine/) removes the ninth coefficient on the same lower representatives, leaving at most eight. Its vanishing, the two terminal equations and the full lift remain open.

The [absolute calculation at map rank four](mixed-gluing.md) gives the [first two exterior degrees](mixed-low.md) of that uniform test. It uses the [mixed adjoint classes](mixed-three.md), their [nonlinear action](mixed-moment.md) and the [supported frame](mixed-support.md). The [rotation correction](mixed-curvature.md) and [exact lifting criterion](mixed-rotation.md) prevent dropping the curvature in the relative problem. The [radial calculation](mixed-tower.md) removes exterior count two for the relative image. For the global absolute image the [three-square comparison](mixed-three-square.md) by `mt_orbit_review` now removes count two at every order. Before taking the last translation residue the required group has three exterior letters. Its vanishing follows from planar degrees two and three on the localization and a polynomial identity in the three ideal indices on the regular chart. The [successive singular strata](mixed-strata.md) concentrate in one degree each. In count two the resulting boundary can be tested by [one cubic residue](mixed-cubic.md). These reductions and the [eighth-order ranks](mixed-eight.md) are due to `mt_five_review`. The [earlier regular ranks](mixed-regular.md) cover weights through 45. The [two-root trace](mixed-trace.md) and [cubic Jacobian](mixed-jacobian.md) give a [finite coefficient test](mixed-symbol.md) that closes exterior count two through tenth order. The [three lower inputs](mixed-seven-input.md) give a conditional route to count three at eighth order. The [degree-zero calculation](mixed-zero.md) is unconditional. The [double frame insertion](mixed-double.md) would remove degree twelve at count six under the same extension hypothesis. The conditional implications earn no credit until the required extension exists. These calculations are due to `mt_five_review`.

For **every** $k\ge7$ and every solution through $k-1$ with those first four representatives, the [two successive frame variations](mixed-uniform.md) by `mt_orbit_review` eliminate scalar exterior count two at frame degrees twelve and sixteen for the same physical residual. On the union $h_{0,2}\ne0$ or $h_{0,3}\ne0$ the four lower inputs have excess $4T_i-3+b>4T_i$ and exterior count including the cover degree equal to $1-b$ modulo four, with $b=5,9,12,16$. This makes all four inputs exact there. The argument includes the positive-loop terms. The [three-slot calculation](mixed-cubic-slots.md) by the same reviewer independently removes all three frame degrees at orders eleven and twelve at the level of the absolute regular kernel. At [orders thirteen and fourteen](mixed-cubic-next.md) the same test leaves $6202-6201=9144-9143=1$ at frame zero before taking the period quotient. Both positive frame degrees have zero kernel. The [grounded contact filtration](mixed-contacts.md) and the same cubic equations also remove [exterior count three through order thirteen](mixed-cubic-motion.md) for any solved prefix with the prescribed first four representatives. The [positive Witt calculation](mixed-positive-witt.md) by `mt_orbit_review` removes count three on the entire global image in frame degree seven for **every** $k\ge7$. The last translation residue reduces the question to four exterior letters. The regular calculation uses the positions fixed at zero and 23 relative tests at the three smallest indices. The [four-letter calculation](mixed-fourth-count.md) by the same reviewer eliminates the entire component in frame degree fourteen at every order. It uses sixteen integral cocycles and 207 line-field tests. The [joint kernel of the two highest frame operations](mixed-top-frame.md) removes degree sixteen at ninth order and degree twenty-one through eleventh order. For the physical obstruction, [the two primitive inputs](mixed-unary.md) by `mt_orbit_review` remove count five in frame degrees five and nine at every order. After both translations the only possible four-slot classes have total index nine or ten. The two positive shear equations and the quadratic line field eliminate them. For the [triple frame component](mixed-triple.md) the same reviewer reduces the global image from order twelve on to fifteen finite pairs. Sixteen integral cocycles in ten quotients complete the rank tests. This eliminates count five for the physical residual at every order. The earlier conditional calculations earn no additional credit.

| Further verified restriction | Credit | Proof |
|---|---:|---|
| Seventh order, all invertible three-space pencils | 0.100 | [All jets and descent](origin/generic.md) using the [normal comparison](origin/companion.md) and [moving frame](origin/toric.md), then [both physical pairings](origin/physical-pencil.md) |
| Seventh order, map rank four, exterior counts two, four, six and eight | 0.040 | [Global frame degrees](mixed-frame-image.md), [pole bounds](mixed-poles.md), [period](mixed-period.md), [two-exterior comparison](mixed-laurent.md) and [higher counts](mixed-exterior.md) |
| Seventh order, map rank four, exterior count five | 0.010 | [Frame insertions](frame-insertion.md), [lower supported groups](mixed-frame-image.md#the-order-of-restriction) and [the two coupled lower equations](mixed-physical.md#four-exterior-letters) |
| Seventh order, map rank four, every exterior count from nine on | 0.010 | [All remaining pole tests](mixed-frame-image.md#all-higher-scalar-exterior-counts-at-order-seven) |
| Seventh order, map rank four, exterior count three | 0.010 | [Transfer of the lower variations](mixed-physical.md) and [the two-exterior input](mixed-insertion.md) |
| Seventh order, map rank four, exterior count seven | 0.010 | [All six-exterior inputs](mixed-six.md) and [the single variation](mixed-physical.md#restriction-at-seventh-order) |
| Seventh order, transverse rank three and map rank three, first quadratic-jet test | 0.025 | [Two-root calculation](quadratic/three-chart.md) and [joint supported lift](quadratic/three-physical.md), including descent |
| Seventh order, transverse rank three and map rank three, second quadratic-jet test | 0.025 | [Repeated root off the distinguished line](quadratic/cusp.md), both Laurent eliminations and the compatible support change |
| Seventh order, regular transverse-rank-three frame, degree seven | 0.005 | [All four counts and the single variation](quadratic/regular/seventh-seven.md) with [independent dimensions](quadratic/regular/seventh-counts.log) |
| Seventh order, regular transverse-rank-three frame, degree five after removing the two higher generators | 0.005 | [The coupled primitive and all exterior counts](quadratic/regular/seventh-nine.md) using [signed lengths](quadratic/regular/seventh-stream.md) |
| Seventh order, distinguished double root, exterior counts ten and higher | 0.003 | [Compatible projected lift, rank 58 and the exterior bound](quadratic/distinguished.md) |
| Seventh order, transverse rank three and map rank three, completion of the third and fourth tests | 0.037 | [Two compatible changes of lift and global support](quadratic/regular/overlap.md), including $0.006+0.006$ at the distinguished root and $0.025$ for arbitrary $F_2$ |
| Seventh order, mixed transverse rank two and map rank three, first test | 0.050 | [Common supported equations](quadratic/cone.md) and [rank-two binary derivative with compatible lift](quadratic/mixed-two.md#one-supported-lift-on-the-entire-first-jet) |
| Seventh order, mixed transverse rank two, joint lift off the two cubic charts | 0.025 | [Ninth insertion](quadratic/mixed-cone.md), [relative fifth insertion](quadratic/mixed-relative.md), [single change of primitive](quadratic/mixed-pair.md) and [the last overlap](quadratic/mixed-noncube.md#the-fifth-generator-and-the-scalar-test) |
| Seventh order, noncube locus, deviation degrees $-7$ through $-4$ | 0.0016 | [Overlap residues at all higher-factor counts](quadratic/mixed-trace.md), with $1111+14383+73427+240968=329889$ |
| Seventh order, noncube locus, deviation degree $-3$ | 0.0004 | [Coupled overlap including the change at degree $-4$](quadratic/mixed-trace-next.md), with $596291+383+5964=602638$ |
| Seventh order, noncube locus, one and two higher factors at all remaining degrees | 0.0008 | [Full Laurent transition](quadratic/mixed-trace-pair.md) with ranks $196+105+10036+4772=15109$, retaining the first five reductions |
| Seventh order, noncube locus, three higher factors at deviation degree $-2$ | 0.0001 | [Joint transition for three factors](quadratic/mixed-trace-three.md), leaving only degrees $-1,0$ in this sector |
| Seventh order, first physical equation, noncurrent terms at $r\ge4$ | 0.010 | [Simultaneous interval and orthogonal comparison](odd/type-i/high/) including the induced change from order two |
| Seventh order, first physical equation, noncurrent terms at $r=3,2,1,0$ | 0.040 | [Joint gravitational test and both lower counts](odd/type-i/noncurrent/), including the linear-vector rows |
| Seventh order, first physical equation, remaining currents through $r=4,3,2$ | 0.030 | [Transport in the marked quotient](odd/type-i/current/) with the gravitational change at each lower count |
| Seventh order, first physical equation, last current at $r=1$ and simultaneous comparison | 0.020 | [Two ranks at one unmarked form and descent to zero](odd/type-i/current/#exact-rows) |
| Seventh order, one field strength with arbitrary vector jets | 0.025 | [Pure-vector primitive and induced bulk flow](odd/retained.md#the-first-physical-equation) |
| Seventh order, second physical equation, quadratic coefficient reduced through $d\ge10,9,8$ | 0.030 | [Strict representatives and first change in relative degree](odd/slab/relative/), with the full induced generator |
| Seventh order, second physical equation, relative degree seven | 0.010 | [Coupled vector brackets](odd/slab/relative/seven/) with $36833=12174+24659$ |
| Seventh order, second physical equation, relative degree six | 0.010 | [The full quadratic symbol](odd/slab/relative/six/) with $292135=80918+211217$ and the induced power-fourteen change |
| Seventh order, second physical equation, $d=5$ through $r=5,4$ | 0.004 | [Distinguished quotients and simultaneous representative](odd/slab/relative/five/) with $3+168=171$ and $4747+34766=39513$ |
| Seventh order, second physical equation, $d=5$ at $r=3$ | 0.002 | [Three pairings and the induced change](odd/slab/relative/five/#three-pairings) with $37597+184862=222459$ |
| Seventh order, second physical equation, $d=5$ at $r=2$ | 0.002 | [Two pairings and the same power-seven change](odd/slab/relative/five/#two-pairings) with $92622+306521=399143$ |
| Seventh order, second physical equation, completion of $d=5$ | 0.002 | [Joint primitive](odd/slab/relative/five/#one-pairing-and-the-full-primitive) with $80468-80463=5$ additional constraints |
| Seventh order, second physical equation, $d=4$ | 0.010 | [Full bracket](odd/slab/relative/four/#the-coupled-bracket) with $2602780=493363+2109417$ and [successive lifts](odd/slab/relative/four/lift.md) |
| Seventh order, second physical equation, $d=3$ at three or more pairings | 0.001 | [Last subcomplex](odd/slab/relative/three/) with $26537=1326+21075+4136$ |
| Seventh order, second physical equation, $d=3$ at two pairings | 0.002 | [Joint constraint](odd/slab/relative/three/#coupled-tests-at-two-pairings) with $862378=95035+767335+8$ and the induced changes |
| Seventh order, second physical equation, $d=3$ at one pairing | 0.003 | [Complete extension](odd/slab/relative/three/low/#exactness-at-relative-degree-three) with $1606232=241821+1364411$ |
| Seventh order, second physical equation, $d=3$ at zero pairings and full lift | 0.004 | [Crossing, simultaneous primitive and transport](odd/slab/relative/three/#one-primitive-and-its-lower-terms) with $2295837=380172+1915665$ |
| Seventh order, second physical equation, $d=2$ on the common three-plane | 0.001 | [Polynomial lift on the plane](odd/slab/relative/two/planes/) applied after the degree-three change, $155542=32166+123376$ |
| Seventh order, second physical equation, $d=2$ on all polarizations and full lift | 0.009 | [Two coupled tests and the two-momentum lift](odd/slab/relative/two/normal/) with $2972197=359727+2612470$, counting the plane once |
| Seventh order, second physical equation, $d=1$ | 0.010 | [Joint bracket and gradient](odd/slab/relative/marked/bracket/) with $662943=101877+561066$, applied to the changed coefficient |
| Seventh order, three field strengths | 0.025 | [One power-seven generator](odd/slab/relative/#simultaneous-primitive) and [the full change at fourteen](odd/through-seven.md#the-physical-equations), including the new one-form term |
| Seventh order, five field strengths | 0.125 | [Same primitive](odd/through-seven.md#the-physical-equations) with $A'_0=A'_2=0$ |
| Seventh order, seven field strengths | 0.125 | [Four-field-strength primitive](odd/quartic/) and [second change at fourteen](odd/through-seven.md#the-physical-equations) with $A''_0=A''_2=A''_4=0$ |
| Seventh order, nine field strengths, actual cutoff and full source | 0.025 | [Lower inputs](wall/eleven-nine.md#the-two-cutoffs) and [all-vector four-spinor identities](wall/paths/four-spin/all-source.md) for the same ninth pair |
| Seventh order, nine field strengths, two-spinor equation | 0.025 | [Common tenth lift](wall/eleven-nine.md#a-common-two-spinor-lift) in the [Clifford quotient through nine](wall/paths/spin-ten/upper/) |
| Seventh order, nine field strengths, formal joint insertion | 0.025 | [Both contacts and the degree-twenty-seven trace comparison](wall/eleven-nine.md#the-joint-insertion-and-the-trace-error) through nine vectors |
| Seventh order, ten-current projection, single fourth trace with six metric currents | 0.005 | [Triple and two-bracket descent](wall/paths/four-spin/one-mark-descent.md#six-two-forms) by the [constant-pair transport comparison](wall/paths/four-spin/labelled/) |
| Seventh order, ten-current projection, quintuple with five metric currents | 0.005 | [Quintuple descent and all homogeneous four-vector exterior terms without a fourth trace](wall/paths/four-spin/one-mark-descent.md#five-two-forms), with the [simultaneous changes](wall/paths/four-spin/one-mark-descent.md#substitution) |
| Seventh order, ten-current projection, direct second contact and pure reduction | 0.005 | [All theta cuts and the inhomogeneous pure equation](wall/paths/four-spin/ten-pure.md), retaining both [bulk changes](wall/paths/four-spin/ten-pure.md#the-closed-adjustment) and the coupled fourth-trace cut |
| Seventh order, ten-current projection, inhomogeneous spinor equation | 0.005 | [Free representatives](wall/paths/four-spin/six-free.md) and [independent operators](wall/paths/four-spin/ten-source.md) with [outgoing closure and the last symbol](wall/paths/four-spin/ten-spin.md) |
| Seventh order, ten-current projection, coupled cuts and bulk change | 0.005 | [Oriented cancellation and seven-vector bulk equation](wall/paths/four-spin/ten-bulk.md), including the ten one-slot replacements at eight vectors |
| Seventh order, nine-current projection, homogeneous ambiguity | 0.005 | [Twelve Clifford terms and both cuts](wall/paths/four-spin/nine-spin.md), including the sourced coefficient with seven metric spectators |
| Seventh order, nine-current projection, two marked factors | 0.005 | [Tangent primitive on two fourth traces, mixed triple and quintuple, and all larger counts](wall/paths/four-spin/two-mark.md) with the [separate adjoint-label calculation](wall/paths/four-spin/operator-chain.md) |
| Seventh order, nine-current projection, single marks | 0.005 | [Two theta contributions](wall/paths/four-spin/seven-cartan.md), [sourced triple on the old currents](wall/paths/four-spin/seven-old.md) and [remaining marks with the seven-metric change](wall/paths/four-spin/seven-rest.md) |
| Seventh order, nine-current projection, paired residues and one common choice | 0.005 | [Higher source](wall/paths/four-spin/nine-high.md) and [cancellation in the full projection](wall/paths/four-spin/nine-joint.md) through nine vectors |
| Seventh order, nine field strengths, return to the bulk | 0.005 | [Bulk primitive and simultaneous ninth equation](odd/through-nine.md), including the gravitational replacements and all three flows |
| Seventh order, eleven field strengths, actual identity | 0.025 | [All lower bulk insertions and three wall derivatives](wall/twelve.md#the-actual-identity-and-simultaneous-changes), including the outgoing equation at eight and the four-spinor cutoff |
| Seventh order, eleven field strengths, third derivative on the ninth input | 0.005 | [Formal pure identity](wall/paths/four-spin/third-contact.md) and [parallel spin paths](wall/paths/four-spin/four-arms.md) by the independent reviewer `mt_orbit_review`, including the Hessian terms at orders zero through three and the direct reflection average |
| Seventh order, eleven field strengths, matching at seven vectors | 0.005 | [Free choice at eight](wall/paths/four-spin/eight-four.md) by `mt_orbit_review` and [simultaneous lift](wall/paths/four-spin/matching.md) of the actual tenth pair and eleventh pure equation, including the new paired residue at eight and both previous bulk adjustments |
| Seventh order, eleven field strengths, odd tenth input | 0.001 | [Three-head scalar, transport and simultaneous boundary](wall/paths/four-spin/odd-ten.md) by `mt_orbit_review`, including the eighth-row tree |
| Seventh order, eleven field strengths, six-spinor input | 0.001 | [Both hexagons on the actual six-spinor insertion and order-zero Jacobi Hessian](wall/paths/four-spin/six-contact.md) by `mt_five_review`, keeping the uncontracted kernel difference |
| Seventh order, eleven field strengths, second derivative on two spinors | 0.003 | [Chiral Hessian correction](wall/paths/four-spin/second-spin.md) and [simultaneous source identity](wall/paths/four-spin/second-source.md) by `mt_orbit_review`, including the ordinary eighth row and the full error before the outer derivative |
| Seventh order, eleven field strengths, common tenth pair in all grades | 0.001 | [Odd lift, higher Clifford degrees and the eighth-row tree](wall/paths/four-spin/high-ten.md) by `mt_orbit_review`, including $-A G_0\Delta_8=G_0(A\Delta_8)$ |
| Seventh order, eleven field strengths, reduced actual six-spinor equation | 0.0002 | [Common removal](wall/paths/four-spin/mark-removal.md) and [higher marked rows](wall/paths/four-spin/high-mark.md) by `mt_scale_review`, with [the four remaining terms](wall/paths/four-spin/six-reduced.md) on the matched solution |
| Seventh order, eleven field strengths, ordinary four-spinor source | 0.0002 | [Jacobi insertion and both rational Hessians](wall/paths/four-spin/ten-principal.md) by `mt_orbit_review`, then [the remaining differential](wall/paths/four-spin/ten-principal.md#restoring-the-metric-terms) including the six-to-four contact on the metric replacements |
| Seventh order, eleven field strengths, corrected ordinary contraction | 0.0002 | [Finite crossing and pole](wall/paths/four-spin/finite-pair.md), [contact identities](wall/paths/four-spin/contact-defect.md) and [matching](wall/paths/four-spin/contact-match.md), with the [paired trace](wall/paths/four-spin/paired-wheel.md) and [independent test labels](wall/paths/four-spin/few-labels.md) by `mt_orbit_review` and [short gauge exactness](wall/paths/four-spin/short-gauge.md) by `mt_scale_review` |
| Seventh order, eleven field strengths, six-spinor contribution to the source | 0.0002 | [Six-spinor comparison](wall/paths/four-spin/six-cone.md) and [signed ranks](wall/paths/four-spin/six-global.md) by the independent reviewer mt_five_review, [split lines](wall/paths/four-spin/six-local.md) and [full current transport](wall/paths/four-spin/six-transport.md), [earliest rows](wall/paths/four-spin/six-earliest.md) by mt_scale_review, [ordinary seventh row](wall/paths/four-spin/three-seven.md) by mt_orbit_review |
| Seventh order, eleven field strengths, single constrained source | 0.0002 | [Common source with the extra tree once](wall/paths/four-spin/simultaneous-seven.md#the-complete-source), [local grades and signed Hessians at eight](wall/paths/four-spin/output-contact.md), [outgoing equation](wall/paths/four-spin/output-eight.md) retaining the six-spinor discrepancy |
| Seventh order, eleven field strengths, actual tenth four-spinor antecedent | 0.001 | [Constrained comparison](wall/paths/four-spin/constrained.md) with exact evaluation and the local error at seven retained |
| Seventh order, eleven field strengths, both contractions through six | 0.001 | [Simultaneous changes](wall/paths/four-spin/simultaneous-seven.md#the-two-evaluation-kernels) by mt_scale_review, [paired error](wall/paths/four-spin/triple.md), [outgoing projection](wall/paths/four-spin/outgoing.md) and [three point maps](wall/paths/four-spin/output-maps.md) by mt_orbit_review. The corrected projection is exact. No claim of vanishing of the full unprojected seventh error. |
| Seventh order, eleven field strengths, balance for the simultaneous solution | 0.081 | [Tenth coefficient and ordered lift](wall/paths/four-spin/ten-four-free.md) by mt_scale_review, [twelfth projection](wall/paths/four-spin/twelve-source.md) by mt_five_review, [independent variations](wall/paths/four-spin/vector-flags.md) by mt_orbit_review, [corrected eleventh projection](wall/paths/four-spin/twelve-joint.md) and [physical equation](odd/through-eleven.md). The preceding entries total $0.044$ of the $0.125$ endpoint. |
| Seventh order, thirteen field strengths, actual identity | 0.025 | [Two bulk primitives, power-twelve match and physical criterion](odd/through-thirteen.md) by mt_orbit_review and [four wall derivatives](wall/thirteen.md) through six, including the seventh-vector term of the twelfth input. The [four-spinor bound](wall/paths/four-spin/eleven-point.md) restricts the outgoing gauge error. |
| Seventh order, thirteen field strengths, pure evaluation error | 0.025 | [Pfaffian creation](wall/paths/thirteen/creation.md), [scalar check](wall/paths/thirteen/scalar.md) and [all 64 transport positions](wall/paths/thirteen/) by mt_orbit_review. [Elimination on the actual equation](wall/paths/thirteen/actual.md) keeps the forcing $dW$ through six and removes the dependence on the pure lift. |
| Seventh order, thirteen field strengths, twelve constant slots | 0.0025 | [Common differentiated lower choices](constant-slots/#the-common-lower-representatives) and [polynomial removal on the rank-two stabilizers](constant-slots/vertical/) by mt_five_review, including the induced thirteen-field change |
| Seventh order, thirteen field strengths, eleven constant slots | 0.0025 | [Normal transport and common polynomial changes](constant-slots/normal/) by mt_five_review, including [all linear insertions](constant-slots/normal/detection.md) and both prime replays |
| Seventh order, thirteen field strengths, ten constant slots | 0.0025 | [Strict Taylor ranks and witnesses](constant-slots/normal/five.md) by mt_scale_review, [transport](constant-slots/ten/transport.md) by mt_five_review, [joint action on the two labelled fields](constant-slots/ten/two-waves.md), [constant insertion](constant-slots/ten/positive.md) and [polynomial return](constant-slots/ten/). All six preceding equations and both higher zeros are preserved. |
| Seventh order, thirteen field strengths, nine constant slots | 0.0025 | [Polynomial return](constant-slots/nine/) from [normal transport](constant-slots/nine/transport.md), [strict ranks](constant-slots/nine/strict/) and [both frozen actions](constant-slots/nine/five/), including the induced change at fifteen field strengths |
| Eighth order, all invertible three-space pencils | 0.100 | [Uniform normal range, scalar normal ranks and gluing](origin/eight-pencil.md) |
| Eighth order, map rank four, counts four and eight, count five in degree 21 and counts two and six in degree 16 | 0.029 | [Weight 26 and frame products](eight-frame.md) |
| Eighth order, map rank four, count two in degrees zero and twelve | 0.007 | [Two simultaneous pole bounds](mixed-eight.md) and [closed coefficients of all moments](mixed-closed.md) |
| All orders from eight on, map rank four, exterior count three | 0.090 | [Positive ideal and the Euler-relative complex](mixed-positive-witt.md) for the full global image. Order seven already received credit above. |
| All orders from nine on, map rank four, exterior count four | 0.080 | [Global image in frame degree fourteen](mixed-fourth-count.md), with orders seven and eight already counted |
| All orders from eight on, map rank four, count five in degrees five and nine | 0.063 | [Two translations and the positive ideal](mixed-unary.md) applied to the linearized equation of the same solved prefix |
| Ninth and tenth orders, map rank four, count five in frame degree 21 | 0.006 | [The two highest primitive operations](mixed-top-frame.md) on global support |
| All orders from eleven on, map rank four, count five in frame degree 21 | 0.018 | [Triple frame restriction](mixed-triple.md) on the global image, including the last order of the simultaneous kernel |
| Ninth order, map rank four, count six in frame degree 16 | 0.003 | [Simultaneous kernel and six-slot ranks](mixed-top-frame.md#ordinary-inputs) |
| All orders from 23 on, map rank four, count six in every frame degree | 0.01296 | [Positive Witt calculation and one marked argument](mixed-six-bound.md), then [splitting two quotient arguments](mixed-six-split.md) on the global image |
| Orders 20 through 22, map rank four, count six in degrees 12 and 16 | 0.003888 | [Same calculation](mixed-six-split.md) at total ideal index at least 24 |
| Order 19, map rank four, count six in degree 16 | 0.000648 | [Two translations and the split test](mixed-six-split.md) at $m\ge19+5$ |
| Orders 17 through 22, map rank four, count six in degree zero | 0.006336 | [Translation, all positive shears and two line fields](mixed-six-shear.md) on the global image |
| Eighth order, map rank four, count six in degree zero | 0.004 | [All fourteen poles](mixed-zero.md) including the length-thirteen output |
| Eighth order, map rank four, every exterior count from nine on | 0.010 | [All 41 pole tests](mixed-tail.md) with 7,384,115 middle coefficients |
| Ninth order, nonresonant invertible three-space pencils | 0.040 | [Plane class of weight 22 and the two remaining spectra](origin/nine-pencil.md) |
| Tenth order, nonresonant invertible three-space pencils | 0.040 | [Two rank-two limits](origin/vertical.md) and [the three remaining spectra](origin/ten-pencil.md) |
| Ninth and tenth orders, map rank four, count two in degree zero | 0.008 | [Uniform period and the two remaining finite kernels](mixed-higher.md) |
| Ninth and tenth orders, map rank four, count two in degrees twelve and sixteen | 0.012 | [Jacobian coefficients](mixed-jacobian.md) and [polarized equations through third degree](mixed-symbol.md), with uniform reduction of higher degrees |
| Eleventh and twelfth orders, map rank four, exterior count two at every frame degree | 0.012 | [Three-slot residue test](mixed-cubic-slots.md) with ranks $2608,4126$ at frame zero, the [period](mixed-period.md) and full rank at frame degrees twelve and sixteen |
| Thirteenth and fourteenth orders, map rank four, exterior count two at every frame degree | 0.012 | [Corrected pair and cubic equations](mixed-cubic-next.md) of ranks $6201,9143$ at frame zero, the [period](mixed-period.md) and full rank at both positive frame degrees |
| All orders from fifteen on, map rank four, exterior count two at every frame degree | 0.036 | [Regular extension and translation residue](mixed-three-square.md), on the full global image in frame degrees $0,12,16$ |
| Eleventh through fourteenth orders, nonresonant invertible three-space pencils | 0.096 | [Scalar multiplicities](origin/scalar-multiplicity.md), [cyclic charts](origin/cyclic-leading.md), [vertical ranks and descent](origin/generic-fourteen.md) and [plane ranks](planar-chains.md) |
| Fifteenth order, nonresonant invertible three-space pencils | 0.0144 | [Repeated-root derivatives and all positive counts](origin/generic-seventeen.md) with [weight 52](planar-later.log) |
| Sixteenth order, nonresonant invertible three-space pencils | 0.0144 | [All positive counts](origin/generic-seventeen.md) and the [weight 56 scalar test](planar-later.log) |
| Seventeenth order, nonresonant invertible three-space pencils | 0.0144 | [Vertical restriction](origin/generic-seventeen.md) with the [weight 60 plane test](planar-later.log) |
| Eighteenth order, nonresonant invertible pencils, all $h\ge2$ and the kernel at $h=1,R=3$ | 0.0054 | [Vertical translation ranks, repeated roots and descent](origin/generic-eighteen.md) |
| Eighteenth order, same open, kernel at $h=0,R=1$ | 0.0036 | [Both Euler variations and the axis restriction](origin/scalar-axis.md) |
| Eighteenth order, completion on the nonresonant invertible open | 0.0054 | [Weight 60, degree eleven](origin/plane-witt-six/) for the one-ghost term, [weight 64](planar-eighteen.log) for the scalar, and [descent](origin/generic-eighteen.md) |
| Nineteenth and twentieth orders, scalar part on the nonresonant invertible open | 0.00432 | [All frames, full Taylor cutoffs](origin/scalar-multiplicity.md#scalar-vanishing-through-order-twenty), using the [coupled axis](origin/scalar-axis.md) and [degree eight](origin/plane-eight.md) |
| Twenty-first and twenty-second orders, scalar part on the nonresonant invertible open | 0.00432 | [Degree ten at weights 74 and 78](origin/plane-ten/), [all frames and descent](origin/scalar-multiplicity.md#scalar-vanishing-through-order-twenty-five) |
| Twenty-third through twenty-fifth orders, same scalar image | 0.003888 | [Uniform exclusion of index two and the parity bound at three](origin/scalar-multiplicity.md#scalar-vanishing-through-order-twenty-five) |
| Nineteenth order, nonresonant invertible pencils, all $h\ge2$ | 0.00216 | [Exterior placements and vertical rank](origin/generic-nineteen.md) with $2014=196+1818$ |
| Nineteenth through twenty-first orders, kernel at $h=1,R=3$ | 0.00648 | [Seven supported residue identities](origin/generic-nineteen.md#the-vertical-projection-at-index-four), [cubic first derivatives](origin/generic-nineteen.md#the-first-occupied-indices) and translation ranks |
| Nineteenth order, completion on the nonresonant invertible open | 0.00216 | [Plane degree eleven at weight 64](origin/plane-witt-64-68/) and [all-jet descent](origin/generic-nineteen.md#remaining-ranks-and-descent) |
| Seventh and eighth orders, regular common-factor quadratic jet | 0.050 | [Cubic test](quadratic/common.md), [global restriction](quadratic/common-image.md) and [eighth order](quadratic/eight.md) |

On invertible three-space pencils the [planar theorem](origin/planar-low.md) holds uniformly on the linear normal family. At seventh order the [resonant comparison](origin/resonances.md) and [double-root calculation](origin/doubles.md) leave exactly [two tests on the global image](origin/two-cycles.md), one for each spectrum $(1,1,-2)$ and $(2,1,-3)$ up to permutation and scale. The pairings on the respective open generators are $224,56$. On the [same physical residual](origin/physical-pencil.md) they are both zero. The [scalar normal comparison](origin/scalar-normal.md) eliminates the fifth-order contribution locally with the induced change at sixth order. A single Hamiltonian variation of the resulting sixth-order term misses both cycles. This calculation is due to the independent reviewer `mt_scale_review`. The same [choice through order six](frame-insertion.md) also removes the degree-nine frame coefficient. At map rank four the [lower interaction test](mixed-physical.md) removes counts three, five and seven. Thus the physical restriction vanishes on the entire map-rank-four open. The [joint restriction](mixed-physical.md#restriction-at-seventh-order) leaves map rank at most three outside the invertible three-space locus. On the transverse-rank-three orbit of map rank three the [mixed coefficient](quadratic/nearby.md) determines an open containing every possible meeting with a regular pencil of quadrics. The [weighted adjoint calculation](quadratic/adjacent.md) and [root cover](quadratic/three-chart.md) leave frame degree seven on the chart and fourteen on its overlap. The [two frame transgressions](quadratic/three-physical.md) remove both with the same solution through six. This calculation by `mt_orbit_review` leaves $b^2=4ac$ on this orbit. The [repeated-root calculation](quadratic/cusp.md) uses two simultaneous weights and a supported translation pair to exclude $a\ne0$ as well. The remaining binary quadratic is $cz^2$, including zero. On $c\ne0$ the [distinguished-root calculation](quadratic/distinguished.md) by `mt_scale_review` gives incoming rank 58 on 58 coordinates at count ten and excludes all larger counts. The [two tests](quadratic/distinguished.md#two-refinements-of-the-tests) at counts two and six are both covered by the regular-frame proof below. The [separate two-insertion identity](quadratic/frame.md) at zero first jet would require compatible lower support there.

A second test at transverse rank three keeps both first-jet parameters regular. The [support comparison](quadratic/regular/puncture.md) injects the entire restriction on this open into the [absolute frame](quadratic/regular/frame.md). The [polynomial curvature primitive](quadratic/regular/cube.md) splits off the degree-five generator. The [translation quotient](quadratic/regular/pairs.md) and [scalar ranks](quadratic/regular/ranks.md) leave at most 167 scalar classes, all at exterior count seven. For the [physical quotient](quadratic/regular/physical.md) the [coupled rotation calculation](quadratic/regular/rotation.md) reduces this bound to 20, including at most ten from [relative classes](quadratic/regular/radial.md). These comparisons and rank calculations are due to `mt_orbit_review`. With the [first curvature variation](quadratic/regular/variation.md), the [simultaneous insertion](quadratic/regular/insertion.md) by `mt_orbit_review` further reduces the bound to eleven. The [second curvature variation](quadratic/regular/second.md) gives the coefficient $3/10$ of the fifth derivative and both terms differentiating the Hessian in the vector symbol. The [lower frame equations](quadratic/regular/lower.md) and the [next Bianchi equation](quadratic/regular/bianchi.md) reduce the scalar bound to **two**, at most one from the fifth input and one in its kernel. The Bianchi argument is due to `mt_orbit_review` and the [two successive matrix reductions](quadratic/regular/seventh-transfer.md) to `mt_five_review`. These dimension bounds carry no credit. The [joint degree-five primitive](quadratic/regular/seventh-nine.md) uses $4818836=3331352+1487484$ at the last exterior count. This eliminates the degree-five component after projecting off degrees seven and nine. For the degree-seven input, the [eleven-letter calculation](quadratic/regular/seventh-eleven.md) and the [last seven-letter calculation](quadratic/regular/seventh-seven.md) finish all four exterior counts. The latter gives $7216319=3042824+4173495$. The [transfer by signed length](quadratic/regular/seventh-stream.md) and the incoming calculation are due to `mt_five_review`. This leaves the scalar projection.

The [first functional](quadratic/regular/zfifth.md) tests the connecting class of the fifth input by a polynomial in seven exterior letters with at most three derivatives in $z$. With that input zero in the regular quotient, the [second functional](quadratic/regular/axis.md) tests the remaining positive-level class on ordinary quintics of Taylor order eighteen. The two augmented ranks are $132273+174558=306831$ and $159472+265980=425452$. The first test and the [loop bound on the scalar differential](quadratic/regular/grounded-weight.md) are due to `mt_orbit_review`, the second test to `mt_scale_review`. The [Darboux overlap](quadratic/regular/overlap.md) of two planar charts gives nonzero changes of these values, $110$ and $220$ modulo $251$, using the Metoki class and the [lifted area cocycle](quadratic/regular/area22.md). The later change leaves the first input fixed. The proof by `mt_orbit_review` removes the scalar output and hence the entire open, even at $F_2=0$. The [seventh obstruction now has a global lift](quadratic/regular/overlap.md#returning-to-the-full-first-jet) to common-factor first jets of transverse rank at most two.

On the remaining map-rank-three orbit write $F_1=dz\wedge d(q+zy)$ with $q$ nondegenerate in two variables. The [joint support calculation](quadratic/cone.md) retains the two lower insertions with the obstruction. For the cubic $P_3=a y^3+b y^2t+c yt^2+d t^3$ on the kernel plane the [two simple roots of $\partial_t P_3$](quadratic/mixed-two.md) give $2zu_n'+(n+1)u_n=0$ on each possible leading vector coefficient. Polynomiality forces $u_n=0$. The three remaining Laurent coordinates and the rotation transgression remove the absolute obstruction for $c^2-3bd\ne0$, including $d=0$. This calculation by `mt_orbit_review` leaves a single supported lift on the complementary mixed locus together with map rank at most two. The [double-root calculation](quadratic/mixed-simple.md) gives exactness on vectors precisely for cubics that are not cubes. It proves vanishing on each affine open $\alpha I^3+\beta J^2\ne0$ separately and a further assertion with two extra supports. The [fourth-root character](quadratic/mixed-sign.md) excludes the individual degree-seven generator on the overlap. The [binary gauge calculation](quadratic/singular-transition.md) identifies the first variation with the first Moyal correction and eliminates its first filtered transition on products. These calculations by `mt_orbit_review` leave higher transitions and the common lift to be tested.

The [higher passive calculation](quadratic/passive-products.md) by `mt_orbit_review` removes the first curvature transition at a single filtered step. To settle the joint lift, the [seven-input minor](quadratic/mixed-96.md) instead gives $96$ independent columns and zero relative kernel at principal weight 45. The [relative comparison on the two higher ranks](quadratic/mixed-levels.md) uses a change of sign on the three-dimensional fibre and the full radial ranks. Together with the [varied fifth generator](quadratic/regular/multiplier.md) this gives [two insertions on one lift](quadratic/mixed-pair.md). The [noncube calculation](quadratic/mixed-noncube.md) by `mt_orbit_review` now removes the last overlap for $I\ne0$ or $J\ne0$. This completes the three checks $0.005+0.005+0.015$ for that union. On the remaining noncubes the obstruction reduces to one scalar image with support at $c=d=0$, $b\ne0$. The joint lift is independent of the filtered transition calculation.

The [binary Hamiltonian action](quadratic/mixed-anchor.md) keeps the rotation curvature and all jets. It gives a [four-exterior test](quadratic/mixed-four.md) on the mixed orbit. The [length filtration](quadratic/mixed-length.md) and [degree-one calculation](quadratic/mixed-one.md) reduce the three inputs to signed lengths $-5,-4,-3$. The [leading lengths](quadratic/mixed-zero.md) have nonzero cohomology before coupling. The [next length](quadratic/mixed-lift.md) and [highest pole equations](quadratic/mixed-top.md) constrain their lifts. The [simultaneous pole calculation](quadratic/mixed-poles.md) bounds the first leading coefficient at each of the two lower weights by $674+3-45-631=1$. The [first rotation transition](quadratic/mixed-rotation.md) by `mt_orbit_review` vanishes on the simple passive poles with three higher factors by $81$ rational identities. On the same simple poles the [coupled higher trace](quadratic/mixed-rotation-source.md) has rank $1145$ out of $1145$ in the quotient at poles five through eight. At pole four the [five remaining images](quadratic/mixed-rotation-five.md) are independent on simple passive targets. Allowing passive primitives through $1/(f^3h)$ gives $33$ independent relations, still of rank $33$ after adjoining those images. The integer identity holds on all $2117$ columns. The [same primitive at both rotation poles](quadratic/mixed-rotation-joint.md) now exists on all fourteen simple passive source classes. For a global ordinary input starting at exactly three higher factors, the [support and translation test](quadratic/mixed-rotation-translation.md) leaves one possible [Hessian class](quadratic/mixed-rotation-edge.md), also with a common primitive. Allowing [first passive doubles at every rotation pole](quadratic/mixed-rotation-doubles.md) gives rank $18965$ on $18966$ columns, and that class still suffices. Deeper passive orders and the two varied inputs remain open. For the last noncube restriction the [two affine opens](quadratic/mixed-shear.md) give an explicit shear equation. The [linear residue calculation](quadratic/mixed-trace.md) and [first nonlinear change](quadratic/mixed-trace-next.md) by `mt_orbit_review` remove the first five degrees on this locus. The [full change of the passive variables](quadratic/mixed-trace-pair.md) gives a simultaneous representative starting at deviation degree $-2$ with at least three factors of Taylor order four or higher in the binary potential. At a nonzero cube the [count-five test](quadratic/cube-support.md) is exact, but count one and support of the lower inputs remain open. The [first curvature action](quadratic/cube-curvature.md) there is nontrivial on fluctuations. The binary action and shear calculation are due to `mt_orbit_review`, and the pole, prolongation and cube tests to `mt_scale_review`.

For the [odd auxiliary interaction](odd/), the [same mixed first jet](odd/mixed/) leaves at most fourteen relative classes at weight twenty. This estimate is on the whole orbit, including the zero cubic. It gives no lower bound or additional score. For a lift to the zero pencil, the [quadratic-vector identity](odd/zero-regular.md) eliminates the two regular quadratic restrictions at this auxiliary weight.

At map rank one the same auxiliary coefficient has two vanishing restrictions by `mt_scale_review`, for a [smooth transverse ternary cubic](odd/one-cubic.md) and on the [reduced intersection chart](odd/one-points.md). The [formal triangle calculation](odd/triangle-nonlinear.md) and [descent at nonzero quartic](odd/one-quartic.md) remove the whole nonzero-quartic chart in this relative group. On its union with the smooth open, the [overlap calculation](odd/one-overlap.md) gives at least $1516$ dimensions in the first three lengths. The restriction from the [larger cubic open](odd/one-image.md) to those lengths [vanishes](odd/one-last.md) after testing the extension through the next length. The [fourth length](odd/one-fifth.md), the [two-quartic test](odd/one-double.md) and the [single-slot equations](odd/one-single.md) by the same reviewer extend this zero projection through the fifth length. The [remaining pairs](odd/one-pair.md), [last eight profiles](odd/one-many.md) and [higher exterior calculation](odd/one-restriction.md) by `mt_scale_review` show that the full restriction from the larger open vanishes. Thus on the rank-one stratum a possible class lifts to support on $\Delta=I_4=0$. On the essential-cubic open the [cusp calculation](odd/one-cusp.md) removes one of the two remaining orbits. For the [conic and its tangent line](odd/one-tangent.md), the two higher counts vanish. At the remaining count, the lengths at infinity are three and four on the two mixed-cubic opens. The graded support reduces to $A=B=0$, with one residual exterior letter. For this support the [normal-pole calculation](odd/one-depth.md) and the [marked potential](odd/one-marker.md) extend the vanishing through [length six](odd/one-sixth.md), keeping all six mixed coefficients regular. The [two-quintic test](odd/one-more.md), [five-slot calculation](odd/one-five-slots.md) and [sextic projections](odd/one-sextic.md) reduce length seven to $11123$. The [current from $1223$](odd/one-current.md) removes that projection, leaving at most $27$ leading profiles in lengths eight through twelve. This leaves the ordinary image and the nonessential cubics open.

The [eighth-order comparison](origin/eight-pencil.md) by `mt_scale_review` treats the whole global image at invertible pencils. It requires no choice of a seventh-order interaction. The [new planar ranks](planar-chains.md) give a single class at weight $28$, in degree eleven. The [collinear five-momentum equation](planar-six.md) by `mt_orbit_review` proves relative planar vanishing in degrees through six at every positive weight. The [degree-seven calculation](origin/plane-seven.md) leaves exactly the weight-eight Gelfand–Kalinin–Fuks class. In [degree eight](origin/plane-eight.md) every positive weight vanishes. The [degree-nine calculation](origin/plane-nine/) by `mt_scale_review` leaves just one dimension at each of weights fourteen and twenty-two, both relative to the linear fields and absolute. Hence at every $k\ge7$ the [scalar projection at normal index one](origin/scalar-multiplicity.md) is zero in every frame. The [cubic Taylor coefficient](planar-soft.md) already determines the full translation-row cocycle in degree seven. At ninth and tenth order the calculations by `mt_scale_review` leave at most two and five dimensions respectively on the invertible open. The [two preceding choices](origin/paired-pencil.md) cannot change these tests when earlier terms agree. With the first four corrections in the common relative representatives, the [grounded contact](grounded-contact.md) has jet derivative order at most three at two loops. This suffices to [exclude every remaining physical projection](origin/physical-higher.md) for any lower solution through eight or nine respectively. These two conditional results by `mt_scale_review` carry no additional score here pending the lower solutions. At tenth order the spectrum $(2,1,-3)$ requires a first derivative as well as a value. The [regular pencils of quadrics](quadratic/adjoint.md), their [supported comparison](quadratic/comparison.md) and [absolute image bounds](quadratic/image.md) also require more work. The [vertical action](zero-first/vertical.md) gives additional bounds at the zero pencil.

At order eleven the [whole invertible open](origin/eleven-pencil.md) has at most five independent tests on the global image. Three have a [positive frame degree](origin/physical-eleven.md) and vanish on the residual of any solved prefix through ten with the specified first four coefficients. The [two frame-free tests](origin/prefix-eleven.md) pair a weight-thirty plane class with the same normal cycles used at order seven. The [two-point Hamiltonian calculation](origin/plane-pair.md) and [remaining comparison](origin/prefix-cubic.md) by `mt_scale_review` show that both frame-free values are independent of the solution through ten when its first four coefficients agree. Neither value follows from that independence. The tests at orders twelve through fourteen exclude every nonresonant spectrum. Their degree-eight plane dimensions are $3686,5853,8971$. The [fixed-degree estimate](origin/planar-ceiling.md) and [polynomial improvement](origin/polynomial-plane.md) give finite weight bounds at fixed normal index. They leave a range of weights and unbounded normal indices. The [shift residue](origin/scalar-residue.md) detects the full scalar normal group. At the first nonlinear index the radial kernel has a basis indexed by $2i+3j=T-19$ with nonnegative integers $i,j$. Extension to the ambient algebra and the value of the physical input remain separate tests. These normal and vertical comparisons are due to `mt_scale_review`. The credit uses only the unconditional vanishing on the nonresonant open at four orders, $4\cdot0.024=0.096$.

At twelfth order the [scalar normal rank](origin/scalar-thirty.md) is $9244=147+9097$, excluding the possible line at normal index ten with two vector letters. The [spectral lengths](origin/twelve-pencil.md) leave four rows. For a solved prefix through eleven with the prescribed lower representatives, the [positive frame calculation](origin/physical-twelve.md) leaves at most $2b_{12,34}+b_{14,32}$ independent components, where $b_{n,w}$ is the relative plane dimension in degree $n$ and weight $w$. The [degree-fourteen rank at weight 32](origin/plane-thirty-two.md) gives $3786=3108+678$, reducing this bound to $2b_{12,34}$. The prefix remains a hypothesis. These tests by `mt_scale_review` receive no additional credit.

The [first spectral derivatives](origin/generic-seventeen.md) remove every positive nonlinear exterior count generically through order seventeen. At order eighteen [weight 64](planar-eighteen.log) gives $37601=1578+36023$, reducing the nonresonant restriction to [one ghost](origin/generic-eighteen.md) in frame degree zero and plane degree eleven. At normal index three the [remaining tensor](origin/normal-eighteen.md) survives in normal cohomology. The cube of the first nonlinear scalar removes the gluing obstruction with coefficient $1934917632$. On the plane at weight $60$, the [Witt calculation](origin/plane-witt.md) leaves only three or four Hamiltonians of $q$-degree at least two in the associated layers. The [alternating transverse inputs](origin/plane-witt-blocks.md) reduce the dimension bound from $366+12473$ to $61+481=542$. The [first transverse differential on a quadratic argument](origin/plane-witt-mark.md) removes $43+438$ further dimensions, leaving at most $18+43=61$. The [two-position map](origin/plane-witt-pair.md) includes exchange at a singleton and reduces the bound to $(18-9)+(43-22)=30$. The [incoming transverse differential](origin/plane-witt-incoming.md) has ranks three and twenty-one. This leaves at most six dimensions, all at one position with six tails. The [marked plane calculation](origin/plane-witt-six/) gives the bound $18+24-1-38=3$ before the three incoming classes. Thus the weight-sixty plane factor vanishes. The entire nonresonant restriction is zero through [order nineteen](origin/generic-nineteen.md). At orders twenty and twenty-one the one-ghost projection vanishes by the [supported vertical test](origin/axis-four.py) and [degree eleven at weights 64 and 68](origin/plane-witt-64-68/) and [72 and 76](origin/plane-witt-72-76/) by `mt_scale_review`. The [uniform degree-eleven theorem](origin/plane-eleven/) by the same reviewer eliminates the $h=1,R=3$ projection in every frame for all $k\ge18$. The plane weight is $4(k-3)$. The [six marked maps](origin/plane-eleven/marked.md#six-direct-tests) detect $4,5,5,1,2,3$ dimensions after passing to the boundary quotients. The index-four test at order twenty-two involves [plane degree thirteen at weight 74](origin/plane-thirteen-74/). The [four](origin/plane-thirteen-four/), [five](origin/plane-thirteen-five/) and [six](origin/plane-thirteen-six/) transverse calculations, the [third-order equation](origin/plane-thirteen-jet/) and the [successive comparisons](origin/plane-thirteen-tail/) leave only four and five horizontal tails. The [five-tail group](origin/plane-thirteen-bound/) has dimension $2874$ and the four-tail group has dimension at most $4464$. This gives the initial bound $7338$. The [coupled descent](origin/plane-thirteen-descent/), [pair restriction](origin/plane-thirteen-pair/), [collision](origin/plane-thirteen-collision/), [three-center test](origin/plane-thirteen-three/), [gluing](origin/plane-thirteen-glue/) and [localization](origin/plane-thirteen-local/) lower it successively to $7077,6903,4259,3986,3651,3520$. The [unmarked transverse bracket](origin/plane-thirteen-fusion/) by `mt_scale_review` gives rank $13432$ on an ambient space of dimension at most $13432$, eliminating the last six-transverse term at four tails. The remaining full plane bound is $3452$. The coupled five-tail contribution is open. Special spectra remain open. At orders fifteen through seventeen the last scalar tests vanish by $13315=786+12529$, $19235=1008+18227$ and $27173=1272+25901$ at [weights 52, 56 and 60](planar-chains.md). The [charge filtration](origin/cyclic-cutoff.md) also excludes spectral torsion for normal index $R<2N-2$ at a distinct spectrum $(N-l,-N,l)$ in coprime integers. Thus at all orders $k$ with zero generic image the same restriction is zero for $N>k/2$. At $R=2N-2$ the [explicit three-cochain](origin/cyclic-line.md) pairs to $(N-1)(N+2)$ on an integral cycle. The [second differential of the charge filtration](origin/cyclic-unique.md) proves this is the sole torsion line, of length one. These two spectral calculations by `mt_scale_review` describe local targets. The [exterior degree and weight bounds](origin/spectral-size.md) by the same reviewer bound both $N$ and $R$ by a constant times $k^{2/3}$. At order $100$ they give $R\le49$ on all charts and $N\le21$ for extra distinct spectra after generic vanishing. At orders $13,14,16$ the nonresonant vanishing extends to $N\ge6,7,8$ respectively. The lower resonances at those orders remain open.

On the [three-square scalar family](mixed-kdv.md) the curvature variation gives the KdV term $3HH_y/2+3g\lambda H_{yyy}$ modulo the $y$-independent part. All subsequent grounded terms [vanish for arbitrary profiles](mixed-kdv-lift.md#the-missing-higher-products). On the subfamily with two constant ghosts the [entire supported cohomology](mixed-kdv-lift.md#all-orders-in-the-curvature-coefficient) lifts to all orders, including the pole with line weight $-2$. For the larger regular chart the [transferred operator](mixed-vector-order.md) increases scalar vector count at least once. The original restriction, first Bianchi test and transfer are due to the independent reviewer. These calculations do not establish a lift from the subfamily to ambient jets.

For one common choice through six, the [three retained seventh-order equations](odd/retained.md) reduce to the first three counts of a single auxiliary self-bracket. In the first equation only the bracket of its pure-vector and two-form-count components occurs. The [determinant-ten extension](odd/through-seven.md) by the independent reviewer gives a fourth equation, at seven field strengths. Removing the first two components of the odd term leaves just the self-bracket of the changed fourth component in that equation. The [six-quadratic calculation](odd/quartic.md) leaves $7862$ coefficients at the leading derivative order before imposing transport. The [transport calculation](odd/quartic/) by `mt_five_review` gives $7862=1537+6325$, $189=1+188$ and $3=0+3$ in the three nonempty excesses. This supplies the fourth primitive, with $d_0 Z_4=A_4-d_2Z_2$. The second flow removes the square at seven and leaves the first three equations fixed. The [interval transfer](odd/slab/transfer.md) converts the pure-vector coefficient into a ten-dimensional gravitational defect. The [comparison with the orthogonal theory](odd/type-i/comparison.md) matches the lower sources through two gauge fields. Use [the two-gauge quotient](odd/retained.md#the-remaining-comparison-at-the-two-ends) for the resulting difference. The [interval coefficients](odd/type-i/high/) reduce the noncurrent part to $r\le3$. The ratio $15120/360=42$ is required by the 126 coupled integer equations. At the next two counts the [coupled gravitational substitution](odd/type-i/noncurrent/) gives $1579+10432-679-3257-8075=0$. At one and zero the deficits are $27295-6290-21005=0$ and $23014-3924-19090=0$. The calculation by `mt_five_review` leaves only currents modulo alternating currents at $r\le4$. The [marked-current calculation](odd/type-i/current/) gives $405=160+245$, $3094=872+2222$, $10143=2009+8134$ and $12083=1666+10417$. Thus $A_0=d_0Z$ and the [induced change at power fourteen](odd/retained.md#the-first-physical-equation) solves the first equation. The remaining source at three field strengths is the self-bracket of $A_2-d_2Z$ with coefficient $3/(2^{32}\pi^{20})$.

At the [fourth interval order](odd/slab/four.md), after removing the first pure-vector term, the part quadratic in the difference of the currents measures the next coefficient. The [injection through order nine](odd/slab/current.md) by `mt_five_review` detects the free-current classes on the actual gauge algebras. A contraction of two quartic tensors on a null Cartan plane gives $125/16$ on the exceptional pair and zero on the orthogonal side. This prevents a direct identification of individual colour factors. The full contact class remains to be tested. Independently, the [relative momentum calculation](odd/slab/relative/) by `mt_five_review` begins the reduction of the quadratic coefficient by relative momentum degree. At degrees nine and eight together the rank equality is $4738=104+1811+2823$. At [degree seven](odd/slab/relative/seven/) by the same reviewer, the joint test of three and four distinguished slots adds five to the outgoing rank and exhausts the remaining dimension at this degree. At [degree six](odd/slab/relative/six/) the two- and three-slot calculations propagate the kernel of each higher weight to the next. The shared elimination and the three-slot calculation are due to `mt_five_review`. The two-, three-, four- and remaining-slot tests contribute $115739+133198+40788+2410=292135$. The [degree-five calculation](odd/slab/relative/five/) uses the [coupled bracket](odd/slab/relative/five/low/#coupling-the-first-two-counts) to eliminate all five possible classes at one pairing. This change leaves the first physical primitive fixed. At [degree four](odd/slab/relative/four/#the-coupled-bracket) the separate counts leave thirteen possibilities. A joint outgoing rank of $161001$ at primary zero removes twelve. The [last primary-one test](odd/slab/relative/four/bracket/#the-final-one-pairing-constraint) raises the projected rank from $2060$ to $2061$, giving $2602780-493363-2109417=0$. The diagonal calculations, the primary tail and the [transport lift](odd/slab/relative/four/lift.md) are due to `mt_five_review`. The [degree-three calculation](odd/slab/relative/three/) removes all independent contributions at two or more pairings. At [one pairing](odd/slab/relative/three/low/#exactness-at-relative-degree-three) the final extension contributes $109-56=53$ additional outgoing ranks. An extra pivot from zero pairings to one gives the joint identity $2295837=380172+1915665$. The [two-momentum lift](odd/slab/relative/three/#one-primitive-and-its-lower-terms) keeps the alternating four-form contribution. At degree two, the [common three-plane calculation](odd/slab/relative/two/planes/) gives $155542=32166+123376$ for the full restriction, including the sixteen alternating determinants. The [full degree-two calculation](odd/slab/relative/two/normal/) gives $2972197-359727-2612470=0$. The two coupled projections contribute the final $34+2$ to the outgoing rank. After the lift with denominator six, the [last symbol](odd/slab/relative/marked/) is linear in the divergence-free vector dual to the wedge of two field strengths. The [two-term translation lift](odd/slab/relative/marked/connecting.md) by `mt_orbit_review` gives a closed pure-vector change. The [joint bracket and gradient](odd/slab/relative/marked/bracket/) have $662943=101877+561066$, including $3+90+10+18=121$ ranks from the gradient and integration. This removes every such last symbol, including the [exceptional loci](odd/slab/relative/marked/top.md). The pure-vector change also contributes to the physical primitive at one field strength. Together these calculations give $A_0=d_0Z_0$ and $A_2=d_2Z_0+d_0Z_2$. The [simultaneous flow](odd/through-seven.md#the-physical-equations) solves the one-, three- and five-field-strength equations on all positive jets.

The [sixth-degree calculation in field strengths](odd/sextic/) by `mt_five_review` reduces four positive vector jets with six closed two-forms to two point tests and one lower integrated class. Successive transport on labelled closed forms removes the point terms in $24+56$ steps. The [inhomogeneous calculation](odd/sextic/restriction.md) also removes the restriction of every class to pure vectors by Euler insertion. This proves $H^{15}(E(5|10))_{20}=0$ and removes the auxiliary square independently of which closed coefficient the wall supplies. It earns no separate credit for the missing even equations.

The [sixth-order construction](sixth.md) solves the local quantum master equation at $u^2=\hbar^4$, including the genuine four-loop contact. This is a polynomial existence result for a common choice of coefficients on the calibrated branch at the flat vacuum. The next term is $\lambda u^2$. The [joint colour calculation](wall/spin21/) and [eighth wall lift](wall/full-eight.md) remove both defects through determinant eight. For that choice the [ninth bulk equation and two projected insertions](wall/ten.md#reduction-to-the-eighth-wall-equation) give a simultaneous bulk solution through determinant ten and power twelve. The resulting nine-form equation completes the 39 to 40 interval, including all its intermediate tests.

| Score | Field strengths | Vectors in the defect | Evidence |
|---:|---:|---:|---|
| 36 | 1 | 15 | [Full bulk at determinant order six](wall/sixteen/sixteen.md) |
| 37 | 3 | 13 | [Full bulk at seven](wall/full-seven.md) |
| 38 | 5 | 11 | [Full bulk at eight](wall/paths/) |
| 39 | 7 | 9 | [Seven-current projection at nine](wall/paths/spin-seven.md) and [simultaneous matching](sixth.md#matching-the-two-higher-primitives) |
| 40 | 9 | 7 | [Full eighth wall](wall/full-eight.md), [both metric projections](wall/paths/spin-nine/contact.md) and [the tenth bulk equation](wall/ten.md#reduction-to-the-eighth-wall-equation) |
| 41 | 11 | 5 | [Eleven-current calculation](wall/eleven.md#the-eleven-current-projection-and-the-bulk-term) and [physical matching](sixth.md#matching-the-two-higher-primitives) |
| 42 | 13, 15 | 3, 1 | [Two terminal equations](sixth.md#eleven-field-strengths-and-the-two-final-equations) |
| 43 | All | All | [One primitive satisfying the ten constant two-form equations](sixth.md#ten-constant-two-form-equations) |
| 44 | All | All | [Regular powers of the cubic coupling](sixth.md#restoring-the-coupling-and-all-fields) |
| 45 | All | All | [Density recursion and potential gauge invariance](sixth.md#restoring-the-coupling-and-all-fields) |

The [fifth-order construction](fifth.md) adds five points for a common solution on all fields, including a thirteen-input correction and its density lift. The [fourth-order construction](fourth.md) solves the local quantum master equation on the full fields through order four in the calibrated ring, at the original vacuum. The strict new vertex has eleven inputs. The proof gives polynomial existence by finite splittings and a recursion for the density. It does not determine a unique representative.

| Fourth-order requirement | Inverse determinant exponent | Result | Points |
|---|---:|---|---:|
| One form | 4 | [All jets](wall/branch.md#eighth-power) | 5 |
| Three forms | 5 | [Same lower coefficient](wall/branch.md#eighth-power) | 5 |
| Five forms | 6 | [Trace projection](wall/projection.md) and [full wall comparison](wall/sixteen/sixteen.md) | 5 |
| Seven forms | 7 | [Seven commuting root factors](wall/seven.md) | 5 |
| Simultaneous Ward primitive | 4 through 9 | [All ten actions, differentiated jets and regular coupling](fourth.md#simultaneous-ward-conditions) | 5 |
| Full fields | 4 through 9 | [Density and potential lift](fourth.md#lift-to-the-full-potential-theory) | 5 |

The wall equation is an auxiliary test. [Heat contact consistency](wall/heat.md#the-two-identities) and the [calibration](wall/initial.md) fix the bulk coefficients. The [first orthogonal relation](wall/projection.md) admits a direct detection test. The [exceptional colour comparison](wall/sixteen/) goes further and removes the complete wall defect through determinant order six. At order seven the [kernel and cokernel argument](wall/seven.md#the-kernel-and-the-cokernel) detects the last independent bulk component at fourth order. [Returning to the physical coefficients](fourth.md#seven-fields-of-form-type) gives one solution of all four equations.

The [orthogonal trace lift](wall/kernel/transport.md#consequence-for-the-order-seven-bulk-equation) and [exceptional colour comparison](wall/full-seven.md) now solve the full bulk and wall system through determinant order seven. At determinant order eight the [eight-current test](wall/eight.md) and the [determinantal resolution of the trace kernel](wall/paths/) solve the full bulk equation. The [ninth trace kernel](wall/paths/nine.md) and [internal half-spinor calculation](wall/paths/fifth.md) solve the remaining nine-form equation at fifth curvature order. The [return to the physical branch](fifth.md#one-choice-of-the-lower-coefficients) chooses the fourth and fifth primitives together.

The [eleventh-order reduction](wall/eleven.md) proves tests 1 through 3 for the next equation. The [two-spinor kernel comparison](wall/paths/spin-ten/comparison.md) proves test 4. At nine the [lower pair through four vectors](wall/paths/lower-nine/) vanishes after joint changes. Together with the [Jacobi and chirality calculation](wall/paths/four-spin/jacobi.md) this completes the first two checks of test 5. The [order-27 restriction](wall/paths/four-spin/top.md) removes the top scalar symbol in the actual chiral theory. The [common primitive at 26](wall/paths/four-spin/axis.md) lowers the relative order to at most 25, including the first differentiated metric current. The [mixed momentum test at 25](wall/paths/four-spin/mixed.md) includes two additional current derivatives and lowers the relative order to at most 24. The [two-row comparison on the projective line](wall/paths/four-spin/bundle.md) gives order at most nine with all derivatives on both currents. It proves steps 4 through 7 of the scalar calculation. The [outgoing quadratic equation](wall/paths/four-spin/descent.md) removes all remaining spinor derivatives, proving steps 8 and 9. The [exact lattice calculation](wall/paths/four-spin/lattice.md) and [four-current test](wall/paths/four-spin/four-currents.md) remove the scalar itself, including the induced changes of the wall source. This proves check 3. The [one-vector proof](wall/paths/four-spin/one-vector.md) completes check 4. It treats both sheaf degrees, including the [extra three relations](wall/paths/four-spin/lattice-odd.md#the-only-additional-relation).

The [two-vector solution](wall/paths/four-spin/two-vectors.md) completes check 5. Its [three-to-four-input bracket calculation](wall/paths/four-spin/third-bracket.md) covers the higher Taylor weights, and the [independent fourth-trace calculation](wall/paths/four-spin/fourth-trace.md) applies before spinor projection.

The [three-vector solution](wall/paths/four-spin/three-vectors.md) completes check 6. In particular the [local calculation](wall/paths/four-spin/root-torsion.md) removes all even open-count torsion in the physical sign. At four vectors the outgoing equation has the spinor bracket of the five-vector coefficient, so homogeneous transport alone would not complete check 7.

The [five-vector classification](wall/paths/four-spin/multi-five.md) removes all terms with several odd paths and one of the three quintuple terms. The [actual bracket calculation](wall/paths/four-spin/five-source.md) retains all six remaining inputs, including derivatives on the fourth traces. These prove tests 1 and 2 for the four-vector coefficient. The [simultaneous source lift](wall/paths/four-spin/four-vectors.md) completes check 7, including the two contacts. The [five-vector calculation](wall/paths/four-spin/five-vectors.md) completes check 8 by the first metric variation. The [paired residue at six](wall/paths/four-spin/six-residue.md) resolves the remaining gauge cocycle with its seven-vector equation. The [assembled source](wall/paths/four-spin/source.md) satisfies both contact identities. These prove checks 9 and 10 and finish test 5. The last two-spinor error is supported at six vectors. The [image of the hexagon](wall/paths/spin-ten/endpoint.md) supplies a correction preserving the eleven-current projection, by the calculation of the independent reviewer `mt_orbit_review`. This [closes the joint insertion](wall/eleven.md#closing-the-joint-insertion) and [removes the degree-twenty-seven error](wall/eleven.md#removing-the-degree-twenty-seven-error), completing tests 6 and 7. The [eleven-metric calculation](wall/paths/four-spin/next-projection.md) proves test 8. The [resulting bulk primitive](wall/eleven.md#the-eleven-current-projection-and-the-bulk-term) completes test 9. Matching the full fourth and fifth coefficients with both induced changes at power twelve gives test 10.

At the zero pencil the [connecting map](zero-first/origin.md) can be computed using [two families of commuting directions](zero-first/projection.md). The [supported puncture](zero-first/shifted.md) has a degree shift of 52. Only orders fourteen through twenty-two can require the extra restriction when reversing the supports. These support calculations, including the terminal vanishing, are due to `mt_orbit_review`.

For every solved Ward prefix the [planar binary response](unrestricted-plane.md) obeys the same five-dimensional recursion even with undifferentiated field strengths and linear vector jets in higher vertices. The [grounded operator](origin/plane-transfer.md) preserves the filtration by normal Taylor order. At a fixed normal index and zero normal linear ghost the same plane operator acts on every normal coefficient. The calculations by `mt_scale_review` leave the equations between different normal indices open.

The [finite-cutoff criterion](uniform.md) reduces the all-order problem to polynomial existence at every finite order. It includes compatibility of choices across cutoffs over the complex numbers. The [seventh-order equation](filtered.md#the-seventh-order-class) has nine terms. The [absolute positive-jet comparison](origin/positive.md) rewrites all four rows of its linear test on the quotient by the ten constant-form actions. The [planar frame theorem](origin/frame.md) bounds the positive-weight puncture by degree nineteen. At the [first possible odd auxiliary power](odd/) the difference group reduces to the middle cohomology of dimensions $3815,20880,69374$. Its [possible support](odd/#support-after-the-rank-three-calculation) now has transverse rank at most two. The [linear obstruction test](filtered.md#the-linear-equations) retains simultaneous changes in the previous three orders. Existence at order seven is still open. The all-order points for positive scales, gauge comparison and symmetry remain contingent on the full local series.

* The [residual action](residual.md) is obtained by eliminating 22 pairs from the twisted super-Poincaré algebra. The ternary bracket on one residual supercharge and two rotations is required by a [four-input identity](residual.md#a-test-on-four-inputs). The membrane four-cocycle induces the central three-bracket with no further central terms. The coherent identities preserve any obstruction class at the origin by a split injection.
* The [heat calculation](scales.md) treats arbitrary smooth compactly supported external fields, the full linear differential, changes of scale and continuous families of flat heat metrics. The calculation is coefficientwise and keeps the physical vacuum fixed.
* For the [one-form current](triangular/) the fourth residual has a field-strength primitive on arbitrary separated two- and three-dimensional fields through two independent triangular perturbations. The [symmetric function pair](triangular/pair/) gives $2670-1578-1092=0$. For the [alternating pair](triangular/both/) the transverse divergence has an injective degree-five map on cohomology by the joint rank $2317$.
* The [first transverse derivative](transverse/normal.md) of the full Ward equation is detected by seven tangent vectors and five ordinary potentials. The marked two-loop part makes no contribution to that derivative. The [polynomial bounds](transverse/characters.md) leave at most $72\,090$ source and $715\,667$ target coefficients before the remaining Ward identities.
* With [eight planar momenta](transverse/low.md), the eleven known corrections give the required first derivative with at least three low Hamiltonians and arbitrary remaining tangent polarizations. [Two tests](transverse/last.md) suffice for the other tangent choices.
* On the [nondegenerate Hessian orbit](hessian.md) the ordinary formal completion has vanishing obstruction in every order. With support on zero constant field strength the first **relative** class on that open stratum occurs at order nine. Its absolute image vanishes. The excluded strata require separate tests.

The weight-forty-five input at frame degree seven and the new pole, period, Laurent and normalized differential calculations are due to `mt_five_review`, the spectral and two-cycle calculations to `mt_scale_review`, and the quadratic jet calculations to `mt_orbit_review`. The regular rank-three test at weight twenty and the low planar theorem are due to the independent reviewer `mt_scale_review`. The radial calculation is due to `mt_five_review`. The punctured comparison is due to `mt_orbit_review` and the Hessian transgression to `mt_five_review`. Run `bash wall/paths/spin.sh` for the Clifford calculations and `python3 -IB fifth.py | cmp - fifth.log` for both coefficient tests. Run `bash wall/paths/four-spin/twelfth.sh` for the coupled contacts, with `--full` for the signed ranks and transport. The [sixth-order replay](sixth.py) checks the double truncation, the seven insertions and all eight form counts. The [uniform calculation](uniform.py) checks the extension degrees and coupling identity. Run `bash replay.sh` here with Python 3.11 or later, NumPy, SymPy, python-flint and a C++20 compiler with Accelerate or CBLAS. The [wall replay](wall/#replay) has an additional option for the earlier input certificates. The residual transfer and heat comparison were computed by the independent reviewer `mt_scale_review`, the split currents by `mt_orbit_review`, and the transverse and orbit calculations by `mt_five_review`.
