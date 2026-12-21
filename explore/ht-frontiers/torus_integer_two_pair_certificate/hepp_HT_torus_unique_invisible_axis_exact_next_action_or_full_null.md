# Exact next action after a unique shortest axis disappears

Use the normalized paired scalar torus contrast, the specified real average of lateral Laplace integrals, two independent primitive integer sources, fixed real SPD Gram and nonzero real covector. Suppose the shortest reciprocal shell is unique as an unoriented pair, and that its entire horizontal mode family is erased by the known exactly invisible equal-norm E or O reflection condition. The resulting classification is:

- If the transverse reflection preserves the whole reciprocal lattice, the **full contrast is identically zero**.
- Otherwise the first physical Poisson action is **exactly the unique shortest non-axis reciprocal action**, and its coefficient survives by relative jet 24. The next mode has distinct nonzero absolute source labels, not a zero-projection or resonant phase.

This is a fixed-geometry statement, with no moving-shape uniformity. An exact action limit does not assert a nonzero result when the whole contrast is zero. The scalar probe is the normalized paired contrast, not a gauge anomaly.

## 1. Reduced lattice and symmetry

Scale the unique shortest vector to $k=(1,0)$, extend it to a reciprocal basis, and projectively reduce the second basis vector to $\ell=(\theta,H)$ with $H>0$, $|\theta|\le1/2$. The common scale of the two vectors before reduction is the actual shortest reciprocal length $\lambda_k$. Uniqueness gives $\theta^2+H^2>1$, hence $H^2>3/4$. The transverse reflection $R(x,y)=(x,-y)$ acts on lattice coordinates by

$$
 (u,v)\longmapsto(u+2\theta v,-v).
$$

It is a whole-lattice symmetry iff $2\theta$ is integral, i.e. $\theta=0,\pm1/2$ in reduced coordinates. In the exactly invisible E sector the source reflection exchanges $a,b$ and negates $d$. In the exactly invisible O sector it exchanges $-b,-a$ and fixes $d$; the paired kernel is odd under simultaneous source negation. Both transformation laws thus make the scalar spatial kernel odd under R. All horizontal Fourier harmonics vanish at every circle mass because their Fourier factors are fixed by R. When the reciprocal lattice is preserved, this same change of variables proves the full lattice amplitude, its analytic center and the specified real lateral comparison vanish exactly.

## 2. Exact cancellation of the perpendicular pieces

Write the source columns in the integral basis as $a=(N,M)$ and $b=(\epsilon N,L)$, $N>0$, where $\epsilon=1$ for E and $\epsilon=-1$ for O. The erased-axis source symmetry gives

$$
2N\theta=M+\epsilon L,\qquad 2AH=M-\epsilon L
$$

for the transverse component A of a in the length-one frame. Here A≠0 by independence. The a-perpendicular primitive direction has coordinates $(-M,N)$ because gcd(N,M)=1. Its image under R is $(\epsilon L,-N)$, an integer direction perpendicular to b, and is primitive by gcd(N,L)=1. This is a bijection between the two complete perpendicular sublattices even when R does not preserve the entire reciprocal lattice. The equal-norm null amplitude on these branches has opposite signs and identical endpoints by the paired-kernel reflection. Their positive-axis branch pieces therefore cancel on both matching deformed contours. On the erased horizontal axes the massless residues, including their angular projection, are themselves reflection-odd; no subtraction remainder restores those axes. For all other modes use the established exact massless/Laplace matching (the individual nonperpendicular axial labels are integers). This separation does not require a uniformly valid moving-geometry contour.

## 3. First surviving pair and its phase labels

Assume $0<|\theta|<1/2$. For each lattice vector with nonzero second coordinate v, its squared length is $(u+v\theta)^2+v^2H^2$. If |v|≥2 its length is at least 2H, strictly greater than $\sqrt{\theta^2+H^2}$. For |v|=1 the nearest horizontal coordinate is unique because $|\theta|<1/2$. Thus ±ℓ is exactly the unique first non-axis pair; all other non-axis modes have a strict longer-length gap.

Its labels are M,L. The equations above give $M+\epsilon L\ne0$ because θ≠0 and $M-\epsilon L\ne0$ because A≠0. If M=0 or L=0, primitivity forces N=1, contrary to $2N\theta$ being a nonzero integer with absolute value <1. Hence M,L are nonzero and have distinct magnitudes. The local D no-action-gap theorem applies to the relative jets of this mode irrespective of the erased smaller horizontal support. The exact reflection already erases all smaller modes, not just their low jets, and the strict gap to the other surviving modes completes the physical comparison. The first action is therefore

$$
2\pi\lambda_k\sqrt{\theta^2+H^2}.
$$

If the new normalized $\ell$ frame has a nonalgebraic transverse source entry, the stronger local D jet cap 5 applies, by the same projective elimination.

## Dependencies and replay

Earlier unique-axis invisible symmetry: public PR #3, explore/ht-frontiers/torus_integer_two_pair_certificate/hepp_HT_torus_equal_opposite_projection_exact_invisibility_classification.md. The exact physical comparison is public at explore/torus/modewise-massless-Laplace-and-massive-Poisson-test.md; the general next-mode cap follows from hepp_HT_torus_unique_D_all_real_jet5_projection_and_jet24_closure.md. The earlier E example hepp_HT_torus_general_primitive_sources_exact_action_gap.md gives a successful independent normalization for the branch and coefficient test.

The replay checks 8,712 exact small integer label/reflection fixtures, recovers the E example next S2=3328/145, and verifies a separate O example: in length-one coordinates k=(1,0), ℓ=(1/6,2), sources (3,2),(-3,1) in the reciprocal projection basis, physical covector (1,0) in the k frame. Its surviving next pair has labels (2,1), action length sqrt(145)/6, S2=−208/435; the original shortest O family is exactly invisible. Cold runtime 6.77s wall, EXIT0. The theorem itself is the preceding exact lattice/reflection argument, not the bounded enumeration.


[Standalone exact replay](verify_primitive_invisible_axis_next_action.py).
