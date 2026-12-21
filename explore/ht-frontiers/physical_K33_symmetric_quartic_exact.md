# Exact nonzero symmetric quartic current coefficient on physical K3,3

In pinned H=T=1 normalized physical kernel conventions, lexicographic edges directed from vertices 0,1,2 to 3,4,5 and root 5, define the word polynomial W=Σ_e(y_e)^4 (no fourth Taylor factorial). At balanced sources (-1,0,1;-2,-1,3), the exact answer is
K[W]=−(348389542/945945)π²+(43030957/1153152)π⁴ ≈ -0.04210150256.
It is nonzero by transcendence of π (both rational coefficients nonzero). This is the original oriented odd-Pfaffian physical graph density with four holomorphic marks, not an auxiliary current Gaussian model or a signed field-theory diagram sum. A fourth Taylor coefficient of the source exponential includes the usual 1/4!.

By the earlier exact K3,3 symmetry proof, for every balanced source this invariant mark has its degree-eight source polynomial divisible by Δ_L Δ_R and then has the unique separately symmetric, anti-part-swap degree-two channel p_2−q_2, where Δ=prod_(i<j)(λ_i−λ_j) in the stated vertex order and p_2,q_2 are centered squared source norms. At the fixture Δ_L Δ_R(p_2−q_2)=−480, so the full coefficient is
Δ_L Δ_R(p_2−q_2) [(174194771/227026800)π²−(43030957/553512960)π⁴].
This gives the first *allowed by those symmetries* degree of a nonzero fully permutation/transpose-invariant insertion; independent first individual-edge marks were archived previously.

## Pinned archive scope and exact calculation
Baseline a2a2f09724735498075b8050a9ec0b02d33f87c7: topological-completion archives bare and first marks; three-point-periods archives the all-finite-order scalar reduction with displayed mixed degree-two examples. These archived results serve as scope and controls, not a claim about publication priority. The first-current numerical indications are superseded by its existing exact archive.

Construct the canonical physical Pfaffian numerator with pinned topological_polynomial.BulkPolynomial using method pfaffian; exact current numerators C_e satisfy y_e=C_e/U. The bare pointwise polynomial at this source has 1,989 terms at q=9/2 (its integral is zero by symmetry, not pointwise). Multiplying by Σ C_e^4 collects 1,573,778 terms at q=17/2. Strict scalar convergence is checked by the pinned independent position-space three-point evaluator for each surviving integral. Aggregate coefficients only by the full 72 scalar K3,3 automorphisms, where scalar integrals are unsigned and identical on each orbit: 23,511 nonzero orbit coefficients remain. The final exact rational sum of all orbit moments finished in about 150 seconds. Local source hashes agree with the pin: odd_three_point.py e1b9c014f9cdfa969d6994be97db774627086fdd and halfq.py d20eff945abd9c85b9fa44507e19e1eeeb1983a5.

The q-integrator is the archived Bessel/three-position-star plus perimeter-triangle method; no Monte Carlo, numerical fitting or IBP interpolation enters. Same pipeline independently reproduced the archived first-mark control at the same source, y_03=(14522/1575)π²−(14/15)π⁴ from 352 orbit integrals.

## Independent replay receipts

* Entire integration at λ=(-1,0,1;-2,0,2): the source alternant factor is −192. The bare pointwise polynomial has 1,276 terms; quartic has 1,406,545 terms at q=17/2. Integrating 23,511 scalar orbits gives −(696779084/4729725)π²+(43030957/2882880)π⁴, exactly 2/5 of the primary fixture, after 168.21 seconds. This used the same scalar method at genuinely different charges and rebuilt/reaggregated the numerator.
* At eight asymmetric rational resistance points, the produced polynomial and all nine current numerators were compared to independent original grounded-Laplacian and direct differential-two-form Pfaffian exterior arithmetic; all exact equalities passed. A separate auxiliary-Gaussian polarization identity was also checked at an asymmetric fixture.
* Exact sign for the first fixture: π<355/113 by Machin arctangent alternating bounds (upper five terms for arctan(1/5), lower two for arctan(1/239)). At (355/113)^2, the cleared numerator of the quadratic factor is −58545329013171, so the actual value is negative, not merely nonzero.
* An additional cold replay of the first fixture rebuilt all 23,511 convergent scalar orbits and returned the same rationals. Local graph.py and linalg.py Git blobs are respectively 3d872012ecfea61655d4d5bc82c0bdd38fa79ed1 and 8467c99938aaef347347eeb257984d2d301f4d90, matching the pin. Pinned topological_polynomial.py and _inputs.py fetched directly have blobs 0b30ca4239f73d2f47de2980fdce1159326793c4 and 9751fbd1301edaa5247035654d021effff31c370.

## Read-only replay on complete pinned checkout
Use PYTHONPATH=code:explore/circuit-general/cores, python with python-flint, and disable bytecode if desired. Working tree writes are not needed.

Run [`physical_K33_symmetric_quartic_replay.py`](physical_K33_symmetric_quartic_replay.py) with `--fixture 1` or `--fixture 2`. Each exact run takes several minutes.
