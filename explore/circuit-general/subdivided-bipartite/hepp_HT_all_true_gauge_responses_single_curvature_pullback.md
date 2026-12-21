# All repeated true gauge responses: a single fixed curvature by orbit pullback

This is a finite-regulator formal trace result for the same orientable cotangent wheel model, with smooth compact ordinary color profiles and positive heat cutoffs. It is algebraic and does not assert convergence for general repeated responses or cohomological anomaly freedom. No step expands the effective resolvent in the number of gauge derivatives, although it is understood coefficientwise in sources.

Let d=[Q,·]_graded, V an odd source connection, C=dV+V² its bulk curvature, P the regulated heat propagator, K=dP, and W(V)=κ Str log(I+PV). Use
L(V)=(I+PV)^(-1)P,
E(V)=(I+PV)^(-1)(K−I)(I+VP)^(-1).
For an even infinitesimal gauge direction F, δV=dF+[V,F]. The regulated first-response identity is
δW(V)/κ=Str([I+L(V) C L(V)+E(V)]F),
using the equivalent smooth expression at finite cutoff or subtracting the same identity term at two backgrounds. This follows from dV curvature algebra and the graded trace, as in the previous resolved Ward proof. The explicit I term need not be assigned a standalone trace.

## Pull back the whole orbit before differentiating

Let U(t) be any smooth even formal gauge transformation with U(0)=I, for example a product of ordered exponentials of independently labeled compact zero-form parameters. Write
V^U=U^(-1)(Q+V)U−Q,    C^U=U^(-1) C U.
The tangent at slot i is the genuine infinitesimal gauge variation with F_i=U^(-1)∂_i U, while its pullback is b_i=(∂_i U)U^(-1). Define
P_U=UPU^(-1),   β_U=Q−UQU^(-1)=(dU)U^(-1),
R_U(V)=[I+P_U(V+β_U)]^(-1),  S_U(V)=[I+(V+β_U)P_U]^(-1),
L_U(V)=R_U(V)P_U,   E_U(V)=R_U(V) U(K−I)U^(-1) S_U(V).
Then U L(V^U)U^(-1)=L_U(V), and likewise U E(V^U)U^(-1)=E_U(V). These identities use U even and ordinary multiplication/commutation of the resolved operators. Neither β_U nor the pulled propagator contains C as a separately inserted variable.

To avoid all naked identity traces, set
Δ(V,U)=W(V^U)−W(V)−W(0^U)+W(0).
Apply the first-response formula at V^U and 0^U and subtract; the zero orbit is pure gauge and has curvature zero. Conjugate the whole trace back to the reference frame to obtain the exact finite-regulator formula
∂_i Δ(V,U)/κ = Str([L_U(V) C L_U(V)+E_U(V)−E_U(0)] b_i).
The curvature is the ORIGINAL C, held fixed throughout the gauge-parameter variation. All regulator dependence beyond the pulled propagators occurs in the explicit single K−I insertion inside E_U; the background subtraction prevents treating its identity part as an isolated trace. In particular a flat background leaves the displayed heat defect alone.

## Every higher true gauge response

For a set I of additional distinct derivative labels, denote by ∂_A differentiation in a subset A. Apply ∂_I to the last formula. Its bulk piece is exactly
Σ_(A ⊔ B ⊔ D = I) Str[(∂_A L_U(V)) C (∂_B L_U(V)) (∂_D b_i)].
The assignments are ordered among the two resolved propagators and the parameter; repeated labels give ordinary multinomial factors. Differentiate the displayed E_U-difference separately. This gives every mixed response with one initial true orbit derivative and any finite further number. No derivative acts on C in this frame, so there is exactly one explicit curvature insertion and no order-three obstruction. The formula applies to noncommuting gauge parameters, with their order encoded by U and the Maurer tangent b_i; using ordered exponential coordinates reproduces successive true gauge derivatives. Along a one-parameter path the same formula integrates to Δ(V,U) as a single curvature term plus the integrated defect.

The term “linear in curvature” has this precise meaning: V is still present nonlinearly in the two resolved propagators, and C=dV+V² as a functional of the background. This is not a claim that arbitrary independent background variations, or additional independently inserted curvature probes, have zero second curvature derivative. It only records how true gauge-orbit derivatives can be represented before any heat limit. It explains why a two-curvature/two-scalar trace with its own nonzero reversal signature is not an independently generated term here. Any manipulation that resolves D L into I+LCL+E may transiently display higher curvature factors; the exact pullback formula shows they must recombine, as checked explicitly at second order in the preceding note.

This derivation uses no estimates for removal of the heat regulator or for products of boundary distributions. For a particular continuum sector one must independently control the L_U trace coefficients and the E_U difference before discarding the defect. A direct-only half-space restriction changes the gauge law by wall terms and cannot be substituted into the smooth conjugation formula without separately deriving those terms. No physical anomaly implication is made.
