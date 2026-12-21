# Physics problems and individual scores

Each question starts at **0** on 21 December 2026. The baseline includes the cited literature, [the repository at cf2210e](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/tree/cf2210e56dd71bbb8775974163c242337be24138) and the preliminary separated-line ansatz. Scores are independent of the [subject score](SCORE.md). They measure completed calculations on the stated question. There is no average.

Each number is a cumulative milestone. Advance only on a linked derivation with an exact replay for computational steps. A general theorem can subsume intermediate tests. **100** requires a complete answer in the stated domain. For a yes/no conjecture an admissible exact counterexample suffices. For a requested coefficient, disproving a proposed value still leaves the coefficient to calculate. A later external solution closes the question with its own attribution.

Source links use PDF page numbers. The baseline records what was left open in those versions and the follow-up work checked here. Where a paper asks a broader question, the heading fixes the particular calculation being scored.

## Direct diagram calculations

### 1. Separated M2 line fusion at arbitrary rank

**100/100** · [Costello §1.7](https://arxiv.org/pdf/1705.02500v1#page=10) explains the arbitrary-loop obstruction to computing structure constants. [Ishtiaque, Jeong and Zhou §6](https://arxiv.org/pdf/2408.15712v2#page=38) ask for a direct higher-rank treatment. [Ashwinkumar §3.1](https://arxiv.org/pdf/2408.15732v2#page=15) computes the leading term. At zero we have the [abstract coproduct](https://arxiv.org/abs/2309.16929v3), [direct transverse degrees through two](../explore/line-defects/m2-fusion/profiles.md) and [one-line endpoint identities](../explore/line-defects/m2-fusion/ordered.md).

- **20** Derive the separated Gaussian, orientation and convergence for arbitrary graphs.
- **50** Derive the two-input Ward equation, including all collisions and infinite faces.
- **75** Obtain every two-line polynomial mode including regular terms directly from the heat integrals.
- **100** Prove the result for arbitrary finite collections of distinct parallel lines, all ranks, with compatible nested expansions and parameter specializations. The observable is the line fusion map on polynomial jets.

[Heat derivation](../explore/line-defects/m2-fusion/separated.md) · [All boundary faces](../explore/line-defects/m2-fusion/separated_faces.md) · [Component replay](../explore/line-defects/m2-fusion/separated.log) · [Integral checks](../explore/line-defects/m2-fusion/separated_limits.log). The two-input equation at infinity substitutes the finite one-input sums into the coincident relation. The scalar quadratic input reduces it to the raising commutator (5). Translation and the inverse-square coefficient (6) give the iterated coproduct on every polynomial. Coincident positions are excluded.

### 2. Does every closed chain of five-dimensional propagators vanish?

**100/100** · [Oh and Zhou (38)–(39)](https://arxiv.org/pdf/2103.00963v2#page=16), [§3.8, (117)–(119)](https://arxiv.org/pdf/2103.00963v2#page=30). The proposed cancellation would remove entire loop integrands before integration. [Ashwinkumar (3.1)–(3.2)](https://arxiv.org/pdf/2408.15732v2#page=15) also uses the two- and three-edge cases.

- **25** Reduce the general question to a rank test on edge differences on configuration space.
- **60** Evaluate the full four-edge pullback with the closing-edge differential imposed.
- **100** Decide (119) exactly with the stated propagator away from coincident endpoints. Integrated fusion and contact terms are separate questions.

[Exact counterexample, full square and all-length criterion](../explore/line-defects/cycles.md) · [Replay](../explore/line-defects/cycles.log). The square has a component $-1/(9\sqrt3)$. The two- and three-edge identities survive.

### 3. M5 stress tensor and spin-three Ward terms from five dimensions

**0/100** · [Ishtiaque, Jeong and Zhou (3.27)–(3.33)](https://arxiv.org/pdf/2408.15712v2#page=18) [leave two diagram sums unevaluated](https://arxiv.org/pdf/2408.15712v2#page=19). The fourth-pole coefficient $\gamma_4$ is known algebraically. [Bao and Zhou §§3.1–3.2](https://arxiv.org/pdf/2612.27018v1#page=10) treat an elementary brane, with [central charge one](https://arxiv.org/pdf/2612.27018v1#page=14). The [six-dimensional inflow calculation](physics/m5/README.md) is a different observable.

- **20** Classify the bulk, defect and contact graphs allowed in both missing terms for a stack.
- **50** Integrate the first interacting two-brane correction with fixed contact prescription.
- **75** Derive $\gamma_4$ for every stack size and prove completeness at the required orders.
- **100** Also cancel or determine the residual spin-three term in the first line of (3.32), with the same coupling and current basis.

### 4. First quantum correction to rational M5–M5 scattering

**0/100** · [Bao and Zhou, p. 6](https://arxiv.org/pdf/2612.27018v1#page=6) identify an ambiguity of the tilted coupling. [(4.27)](https://arxiv.org/pdf/2612.27018v1#page=21) gives the classical term. The target is the full coefficient of the squared expansion parameter $\epsilon_1^2$ there for two elementary branes, with the vacuum matrix element fixed to one.

- **20** Determine allowed second-order changes of the tilted coupling modulo gauge equivalence and specified one-body redefinitions.
- **50** Evaluate the connected exchange and iterated exchange on arbitrary oscillator modes.
- **75** Include the backreaction, self terms, contact terms and vacuum division.
- **100** Fix the physical coupling and give the complete coefficient with Ward and three-brane consistency checks. An ambiguity left after imposing the available conditions keeps the physical coefficient open.

### 5. Nonplanar operator products on AdS₃ × S³ × K3

**0/100** · [Fernández, Paquette and Williams, pp. 54–55](https://arxiv.org/pdf/2404.14318v2#page=54) identify difficult integrals beyond the box, bulk loops and arbitrary numbers of bulk-to-defect lines with at most two backreaction legs. Their reference [52] omits the internal fermionic dependence. The [bulk selection rule](../explore/kodaira-spencer/README.md) predates this score.

- **20** Derive the degree and loop selection rules for connected defect products with all K3 cohomology labels.
- **45** Compute a complete nonplanar two-current channel beyond the planar diagrams, including its internal tensor.
- **70** Obtain all products at the first nonplanar order with contact terms and associativity checks.
- **100** Determine the perturbative nonplanar singular products of the closed-string defect generators at every order, with the internal dependence and consistency identities.

### 6. Quantum Yang–Baxter relation at intersecting B-branes

**0/100** · [Ashwinkumar, p. 11](https://arxiv.org/pdf/2605.26080v1#page=11) calls for higher-order computations. [Equation (3.53)](https://arxiv.org/pdf/2605.26080v1#page=17) is the unproved intertwining step. The target is the flat three-surface configuration of §3.

- **20** Determine the local counterterms at pair intersections and at the three-surface move.
- **45** Compute the full order beyond single exchange for the pair operator.
- **70** Establish the intertwiner and three-surface identity through the first order sensitive to this correction.
- **100** Prove both identities for the renormalized operators to all orders or calculate a nonremovable obstruction to the proposed construction.

### 7. The two-loop protected ABJM mixing matrix at any length

**100/100** · [Bianchi (6.1)–(6.3)](https://arxiv.org/pdf/2608.27701v1#page=17) infers the answer through dimension four and [tests it at five](https://arxiv.org/pdf/2608.27701v1#page=21). [The proposed effective-operator derivation](https://arxiv.org/pdf/2608.27701v1#page=22) addresses rapid trace and color growth. [The rank-two spectral solution (5)](https://arxiv.org/pdf/2609.05653v1#page=2) takes the mixing rule as input.

- **20** Construct an operator on gauge-invariant polynomials with the proposed Young-diagram matrix elements.
- **45** Prove a complete bound on the color operators allowed by two-loop diagrams, including disconnected insertions.
- **75** Fix their action at arbitrary length from exact diagram data with no undetermined operator.
- **100** Derive the full result for both gauge ranks and all trace structures in the source scheme, with finite-rank null relations, planar limit and an independent check beyond dimension five.

[All-length derivation](physics/abjm/mixing.md) · [Reconstruction](physics/abjm/mixing.log) · [Independent Wick contractions](physics/abjm/mixing_wick.log). The interacting three-line block is a single-trace tree. The five possible color operators reduce to three nonzero coefficients from (4.27) and the last entry of (4.28). All 121 dimension-six entries agree as polynomials in both ranks. The source supplies the low-dimension spacetime integrals.

### 8. Odd loops of the planar six-point ABJM amplitude

**0/100** · [Fang, Kuo and Yan, pp. 4–5](https://arxiv.org/pdf/2611.15193v1#page=5) obtain the integrated three-loop connected chain as $-\pi^2$ times the one-loop amplitude. They ask whether the odd part of the logarithm continues to be a kinematics-independent multiple of the one-loop answer.

- **20** Derive the complete connected five-loop integrand and its regulated subtraction.
- **50** Integrate the five-loop ratio or compute an exact kinematic variation.
- **75** Control all odd-order singular regions and reduce the finite remainder to an explicit recurrence.
- **100** Decide the all-order statement for the integrated logarithm in the paper's kinematic regions. A nonconstant exact ratio at any order settles the negative case.

## Supergravity and anomaly calculations

### 9. Quantum consistency of the minimal eleven-dimensional twist

**15/100** · [Hahner, Paquette and Raghavendran §4.3.2](https://arxiv.org/pdf/2506.02246v3#page=25) leave the quantum higher brackets open. Use the [classical theory](https://arxiv.org/abs/2111.03049v1) on flat space. The starting point includes the [calibrated fourth equation](../explore/sugra-11d-qme/curvature-coupling/fourth-order/README.md), the [six balanced directions](../explore/sugra-11d-qme/curvature-coupling/fourth-order/rank-four/planar.md) and [shifted examples](../explore/sugra-11d-qme/curvature-coupling/fourth-order/rank-four/imbalance.md).

- **15** Solve the eight-plus-four family with arbitrary tangential polarizations and unrestricted first-plane shifts, with exact rank and image certificates.
- **40** Solve the fourth Ward equation on general five-dimensional momenta and polarizations, including the derivative constraints.
- **70** Construct a recursive local solution of the quantum master equation with control of all higher obstructions.
- **100** Transfer the residual higher symmetries to that solution and verify their quantum identities, or prove the first unavoidable obstruction after allowing the admissible counterterms.

[Eight-plus-four solution](../explore/sugra-11d-qme/curvature-coupling/fourth-order/rank-four/tangent.md) · [Eleven boundaries](../explore/sugra-11d-qme/curvature-coupling/fourth-order/rank-four/tangent.log) · [Independent polynomial checks](../explore/sugra-11d-qme/curvature-coupling/fourth-order/rank-four/tangent_identity.log). After the six balanced directions, the sectors with four and three low Hamiltonians have dimensions three and two. The eleven-column minor is $33$ modulo $127$. The projection uses seven vectors and five ordinary potentials. General momenta remain open.

### 10. The obstruction group of the exceptional Lie superalgebra

**0/100** · [Hahner, Paquette and Raghavendran, p. 25](https://arxiv.org/pdf/2506.02246v3#page=25) specifically identify the unknown twelfth Gelfand–Fuchs cohomology of $E(5|10)$. The [relative vanishing at weight 25](../explore/sugra-11d-qme/curvature-coupling/fourth-order/SEVEN.md) and other tested weights are baseline results. A vanishing anomaly of a particular action need not exhaust the group.

- **20** Give an effective degree-twelve complex and account for the passage from relative to absolute cohomology in each contributing weight.
- **45** Determine a previously open weight relevant to the anomaly and its representatives or contracting maps.
- **75** Control all remaining weights by a proved cutoff or uniform reduction.
- **100** Compute the continuous absolute group in all weights with trivial coefficients, giving generators and independence or a vanishing proof.

### 11. Mason–Wolf anomaly with a nonzero cosmological constant

**0/100** · [Heuveline, ch. 5, printed p. 136](https://arxiv.org/pdf/2507.00772v1#page=152) asks for the one-loop twistor anomaly and its cancellation. [Tran](https://arxiv.org/pdf/2505.13785v2#page=6) and the [later light-cone treatment](https://arxiv.org/pdf/2608.26242v2#page=6) explicitly take zero cosmological constant.

- **20** Derive the gauge-fixed twistor vertices at nonzero cosmological constant including the line-bundle weights and the flat limit.
- **45** Evaluate the full local one-loop wheel for arbitrary external Hamiltonians.
- **70** Descend the representative between projective charts and determine its local cohomology class.
- **100** Decide cancellation in the Mason–Wolf field content by all allowed local counterterms, with an explicit primitive or a nontriviality test. Adding new fields is a distinct completion.

### 12. One-loop gauge anomaly of the dual heterotic Kodaira–Spencer complex

**0/100** · [Mangamuri, Svanes and Tiwary (2.71)–(2.75)](https://arxiv.org/pdf/2611.07178v1#page=17) give a triangular curvature argument and leave the analysis of derivative extensions open. The question concerns the pure gauge-bundle anomaly on their compact Kähler threefold, with the diagonal gauge fixing of §2.4.

- **25** Construct the regulated propagator with the extension maps, constraints and scalar gauge symmetry.
- **50** Determine the extension-dependent one-loop traces for arbitrary background insertions at finite cutoff.
- **75** Control harmonic modes, local subtractions and the infinitesimal gauge variation.
- **100** Determine the exact gauge anomaly in the conventions of (2.6) and verify or correct the Green–Schwarz cancellation. This does not include gravitational or global anomalies.

### 13. Higher-loop anomaly in ten-dimensional holomorphic supergravity

**0/100** · [Ashmore, Murgas Ibarra, Strickland-Constable and Svanes, pp. 35–36](https://arxiv.org/pdf/2507.06003v3#page=35) construct a corrected quadratic theory. The nonlinear extension and higher-loop anomalies remain open. Take the Calabi–Yau fivefold setting and the corrected differential of their §4.

- **20** Construct the first nonlinear vertices compatible with the corrected differential.
- **45** Close the tree master equation and recover the specified one-loop cancellation for the nonlinear action.
- **70** Evaluate the full two-loop obstruction, including counterterm insertions.
- **100** Decide local perturbative consistency to all orders by construction or by an unavoidable obstruction.

### 14. Unprotected masses from the eight-derivative eleven-dimensional action

**0/100** · [Bobev and Gautason, pp. 44–45](https://arxiv.org/pdf/2612.29286v1#page=44) report preliminary numerical evidence for mass shifts on the supersymmetric Corrado–Pilch–Warner solution. The [parallel-flux vertices and magnetic spectra](../explore/sugra-11d-qme/curvature-coupling/parallel-flux/README.md) treat different backgrounds. This is a fluctuation calculation with the proposed action, independent of the local twist.

- **20** Derive the corrected background and flux quantization in the invariant sector at eight derivatives.
- **45** Compute the quadratic kinetic and mass operators including mixing and perturbative removal of redundant terms.
- **70** Extract a field-redefinition-independent shift of an unprotected mode and check a protected multiplet.
- **100** Determine the full physical bosonic Kaluza–Klein mass shifts on this background at that order, with degeneracies and the associated operator dimensions.

## Localization comparison

### 15. Flux signs and the three charge classes in the ABJM twisted index

**0/100** · [Faedo, Lee, Nian, Segati and Zheng, Figure 6](https://arxiv.org/pdf/2612.24878v1#page=31) and [§6](https://arxiv.org/pdf/2612.24878v1#page=33) report a flux-sign dependence and splitting by the charge $j$ modulo three. They already compute several finite-rank indices. The target is the mechanism in their one-fugacity specialization (3.31). Here the bottleneck is the Bethe sum and its Fourier coefficients.

- **20** Derive the three exact charge subsequences from the published rational functions at the first nontrivial rank, with the source Laurent chamber.
- **45** Prove which poles or cancellations change when the magnetic flux reverses and derive the large-charge behavior in each class.
- **75** Establish the mechanism analytically for all ranks shown in the source, including exceptional fluxes.
- **100** Derive the general rank and flux criterion for the splitting from the Bethe equations or an equivalent exact index, controlling competing poles and sign changes.
