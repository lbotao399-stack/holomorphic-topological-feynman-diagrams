# Global exact positive-ray root theorem on the practical half-percent band

For every real q∈[199/200,201/200], the actual fixed-source angular conditional slice S(W,qW), W>0, has exactly one zero. It belongs to (800,825), is simple and crosses upward. The slice is negative at every positive width below this root and positive at every width above it. This is a global positive-ray count on the stated q band, not extrapolation from the bracket, a statement on wider ratios, a zero count for negative analytic continuations, or a sign of total J(0).

The [exact practical bracket proof](J0_HALF_PERCENT_FINITE_BRACKET_UNIQUE_SIMPLE_ROOT.md) give both full-integral endpoint signs and strict normalized derivative on W∈[800,825]. The [exact upper-complement derivative proof](J0_HALF_PERCENT_POSITIVE_UPPER_RAY_COMPLEMENT.md) gives S(W,qW)>0 for every W≥825 on the same band. The new full lower complement independently proves S(W,qW)<0 for every 0<W≤800. Thus there is no omitted width interval. The unique simple roots together form a real-analytic graph in q through the band by the implicit function theorem and uniqueness, with endpoint local continuation available.

## The new lower complement

Use two compact profiles. For 0<W≤8 set η=W/(1+W) and T=(1+W)y; the projective vector is (1−η,y,η,qη). For 8≤W≤800 set ε=1/W and T=W y; use (ε,y,1,q). The signed physical prefactors are respectively C W sqrt(q)(1+W)^(-9/2) and C sqrt(q)W^(-7/2), with the same fixed C<0. In each case y=t/(1−t) gives the Jacobi weight sqrt(t)(1−t)^(7/2) and the homogeneous compact quotient. The checker proves the stripped signed full integral strictly positive throughout both profiles. At W=8 the two pieces meet exactly; W=800 itself is included.

The actual signed numerator is reconstructed with the degree-36 δ-jet, δ=q−1, in the reciprocal variables ε,y. Raw radial channels are degree≤24, allowing exact triangular Newton reconstruction with adaptive lower jet order at high mixed nodes and structural zeros for higher raw δ powers. The subsequent signed padded determinant contraction gives the actual higher coefficients through degree 36. Four independent full raw holdout points test all seven channels. Exact homogeneous transfer η^72 R((1−η)/η,y/η,δ), and the degree 2,1,2 counterparts for geometrical factors, gives the small-W compact chart as polynomials with no singular specialization at η=0.

Only δ-orders ≥37 are covered by an absolute tail. For each actual ε or η strip preserve every y coefficient in the weighted majorant. Bound raw factors with actual local coordinate weights; for small W, δ occurs through ηδ, and [a,b] uses u0≤1−a, u2≤b, weighted u3≤b(1+ρ). Compare several positive weighting radii, including 1/b and 1/(2b) in the small chart, to keep the minimum independent remainder per y coefficient. This corrects the inconclusive all-η absolute majorant of the earlier exploratory q24 run. The retained signed polynomial, computed exactly, is not replaced by its absolute majorant.

Exact Bernstein subdivision in ε/η gives local coefficient intervals, combined with the signed δ polynomial over the full q band or explicitly subdivided q cells. Each accepted outer cell has a complete q cover, positive denominator guards, and a positive lower bound on the full signed t integral. The t bound intersects exact Bernstein range sums with interval linear-Taylor Jacobi moments (using positive-factor second derivative enclosures and signed numerator moments), outward-root rounding and exact dyadic accumulation. No local density sign assumption replaces an integral.

## Complete exact terminal cover

Small chart η intervals, each with one full q band and no unresolved cells:
- [0,1/9]: nodes 0,1/36,1/18,1/12,1/9.
- [1/9,2/9]: nodes 1/9,5/36,1/6,7/36,2/9.
- [2/9,4/9]: nodes 2/9,1/4,5/18,11/36,1/3,13/36,7/18,4/9.
- [4/9,8/9]: nodes 4/9,1/2,5/9,11/18,2/3,13/18,7/9,5/6,8/9.

Reciprocal chart ε intervals, all complete and strict:
- [1/800,1/400]: nodes 1/800,17/12800,9/6400,1/640,3/1600,1/400. The first cell uses four exact q subcells; all others use the whole band.
- [1/400,1/200] and [1/200,1/100]: each one full q cell.
- [1/100,1/25]: cells split at 1/40, both whole q.
- [1/25,1/8]: cells split at 33/400, both whole q.

Total: 23 small and 11 mid ε/η cells, all strictly signed, zero unresolved. Joining the bracket and upper complement does not assume monotonicity of unscaled S in the lower complement. Only the actual sign is certified there.

Replay AFFINE_JSON LAYER_MANIFEST_JSON SIGNED_GRID_CJS both < PRIVATE_STREAM. Author exact EXIT0, wall 1136.759 seconds, peak RSS 1,281,644 KiB (~1.22 GiB). The CLI may instead run small or mid separately; for the global theorem verify all nine terminal PASS blocks and no UNRESOLVED entries. The code SHA is the same previously frozen small-chart source; the full both receipt is now verified. The independent bracket/upper exact checkers are required premises. No private coefficient arrays are emitted.

## Independent replay and scope of the code packet

`python J0_GLOBAL_HALF_PERCENT_POSITIVE_RAY_UNIQUE_ROOT.py AFFINE_JSON LAYER_MANIFEST_JSON SIGNED_GRID_CJS both < PRIVATE_STREAM` runs the exact algorithm with authenticated input, or replace `both` with `small` or `mid` for separate replays. Checker SHA-256: `4dcaffba21b672fe6991d0d956d07c4ee76b9d7ac6b0d661b2af07a080553ee0`. Independent, disjoint processes both exited zero. Small: all four strips, 23 signed cells (964.618 s); mid: all five strips, 11 signed cells (871.562 s). Neither emitted an unresolved cell. The small and reciprocal charts meet at W=8, the finite and lower charts at W=800, and the finite and upper charts at W=825, all with the same signed normalization. The protected inputs and signed coefficient arrays are intentionally excluded. The result concerns a conditional integral with the remaining source ratio held fixed, not the sign or zero count of the integral over both remaining source coordinates.
