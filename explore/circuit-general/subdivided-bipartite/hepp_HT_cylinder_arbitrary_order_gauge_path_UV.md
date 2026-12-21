# Arbitrary finite labeled order in the one-neutral cylinder gauge-path sector

## Theorem and precise polarization

On flat C×S¹ take the same rank-two cotangent matter complex, product heat kernel, and finite common Schwinger arm box. Take one closed neutral degree-one source χ=dt Id and any finite number m of colored degree-zero primitives f_i, smooth, periodic and compactly supported in the noncompact complex projection. Their supports may overlap arbitrarily. Use even formal variables t_1,…,t_m and a single neutral variable; keep only the coefficient linear in neutral. Color is an ordinary representation commuting with the neutral identity. The algebraic gauge-conjugation completion is valid at every finite order. For this specified sector its scalar supertrace coefficients extend to the limit ε→0 followed by L→∞, and the completed coefficient with at least one colored label vanishes.

Set F=Σ_i t_i f_i and A(s)=χ+e^(−sF)Qe^(sF)−Q in the given representation. For each nonempty label block B define
C_B=(1/|B|!) Σ_(σ ordering B) [[…[Q f_(σ1),f_(σ2)],…],f_(σ|B|)],
with C_{i}=Qf_i and fixed left nesting. It is the coefficient of ∏_(i∈B)t_i in the corresponding local source term, after removing s^|B|. The completed coefficient is
Σ_(π a set partition of {1,…,m}) W_(|π|+1)({C_B:B∈π},χ)=0,
where W_n arguments denote distinct-label polarized coefficients of κ Str log(1+Pρ(A)), not further divided by a permutation factor. Expansion in the commuting source variables proves the set-partition formula; the commutator coefficients come directly from e^(−sF)Qe^(sF), rather than a choice of recursive reassociation.

The finite regulated derivative is controlled by the exact identity in hepp_HT_cylinder_three_exact_nonlinear_Ward.md. Namely d=[Q,·], P=∫_(ε)^L Q*H_t dt, K=dP, V=ρ(A(s)), R=(I+PV)^−1; using Maurer–Cartan,
(1/κ)∂_s W=Str[(I+R(K−I)(I+VP)^−1)ρ(F)].
Use its equivalent smooth expression before interpreting the trace. At each relevant mixed coefficient the naked Str ρ(F) has no such coefficient. The remaining terms all have exactly one heat defect K−I inserted into a cycle and some number k of ordinary derivative propagators. A primitive insertion ρ(F) of degree zero and one neutral insertion remain. The trace can be taken at strictly positive cutoffs before the following passage to the limit.

## Dimension/order criterion for a lower Ward endpoint

For a single H_ε endpoint in a homogeneous heat cycle with k first-derivative heat arms of times a_i, let s=sum_i a_i and R0=s+ε. Suppose one can subtract a relative Taylor jet of order q−1 whose integrals vanish exactly, leaving a uniform remainder bounded by C times the sum of q-th powers of relative distances. The Gaussian derivative/distance bounds and convolution give, up to harmless heat time widening, R0^(q/2) H_(cR0)(0)∏ a_i^(-1/2). After passing to ratios of the k arms, the small-time radial majorant is
s^(k/2−1)(s+ε)^((q−D)/2),
where D is the real heat dimension. The ratio weight ∏p_i^(-1/2) has finite Dirichlet integral. Thus k+q>D is sufficient for a uniform integrable lower endpoint and literal fusion under the remaining time integrations. If k+q=D, this criterion alone yields a logarithm and does not establish removability. This is a criterion for this scalar cyclic trace structure with a homogeneous kernel and bounded smooth profile jets; it is not a generic degree formula for subgraphs with multiple independent collision cycles.

Here D=3, and every k satisfies the criterion or vanishes:
- k≥4: q=0 suffices, so higher orders introduce no additional lower endpoint condition.
- k=3: the product of three derivative kernels is odd under simultaneous relative reversal. The frozen profile term vanishes, giving q=1.
- k=2: the exterior supertrace only keeps the antisymmetric fully saturated pair. It therefore has one holomorphic and one topological derivative. The frozen-profile contribution vanishes by separate holomorphic or circle reversal of the product heat; the first Taylor jet vanishes under simultaneous reversal because the two derivatives are even together. Thus q=2.
- k≤1: rank-two exterior saturation makes the supertrace identically zero.

Shortest odd relative circle displacements can be used for Taylor remainders off the measure-zero antipodes; profiles are smooth periodic. Uniform remainders follow by lifting along shortest arcs. The standard heat derivative estimates follow from periodizing the Euclidean bounds, also after multiplication by powers of distance. At fixed other times the fused multiplication is the literal H_ε→I limit. The uniform radial bounds permit this replacement inside all finite-label coefficient integrals, cancelling the identity in K−I; no lower residue is left by this completed variation.

## Upper defect and existence of the coefficient traces

For H_L between compact projected endpoints, the kernel is O(L^−1); this retains the circle harmonic term and uses decay in the C factor. Cutting that edge leaves a path. A time-integrated ordinary derivative edge on compact endpoint sets is O(dist^−2) near its diagonal in D=3 and has integrable large-time tail. If both neutral arms remain on the path, their constant wedge composes to a topological derivative-marked arm with positive Schwinger length weight bounded by its total time; its integrated bound is O(dist^−1) and its large-time tail is exponentially suppressed because the topological derivative kills the circle harmonic kernel. These bounds multiply along a path in the remaining compact integration coordinates and can be integrated successively. If H_L itself touches neutral, compose the constant wedge through heat with the neighboring arm first. The resulting kernel between compact adjacent vertices has one derivative and time L+a, so its a integral is O(L^−1), with a separately exponential circle-gradient term; the remaining ordinary path is integrable. Hence every upper endpoint tends to zero at each finite order.

The original polarized wheel coefficients also have the stated limits. At vanishing total time the n-derivative cycle without a Ward heat factor gives radial bound R0^(n/2−1−3/2) before subtraction. For n≥4 it is integrable. At n=3 use the same odd frozen-profile subtraction. For n=2 and n=1 the unmarked rank-two exterior supertrace is pointwise zero (two opposing displacements in the former are collinear). For large arm times, collapse the unique neutral vertex first into its marked arm. Any long ordinary edge can be bounded by the integrable t^−2-plus-exponential estimate between compact endpoints, leaving an integrable path; any long marked arm has the exponential circle-mode bound and also leaves a path. This proves coefficientwise scalar trace convergence in the specified cutoff order, not trace-norm convergence of each separately fused diagram. It also does not exchange finite labeled order with an infinite perturbative series.

Consequently the finite-cutoff defect vanishes in these coefficients and ∂_sW has zero mixed coefficient. Integrating in s proves the displayed nonlinear completion. This is one neutral source, one cyclic loop, rank-two flat product HT, and compact smooth gauge-path tests. Multiple neutral sources, holomorphic/current marks, noncompact colored tests, compact complex factors with joint zero modes, and general loops or multiloops need separate analysis.
