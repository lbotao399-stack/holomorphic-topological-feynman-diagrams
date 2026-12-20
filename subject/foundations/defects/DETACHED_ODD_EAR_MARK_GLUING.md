# A nonzero odd marked block and a rank-seven simple physical example

> **Normalization correction:** The block formula below includes the [original-measure articulation conversion](ARTICULATION_ORIGINAL_MEASURE_NORMALIZATION.md).


This construction avoids estimating the nuisance moments of the rank-nine three-K4 path. It uses a distinct simple topology: an odd five-vertex unbalanced block with a passive two-edge ear, glued at the ear vertex to one even K4. The odd block has identically zero unmarked localized value but a strictly nonzero singly marked value. This enables two-block gluing that is forbidden if both standalone blocks are even K4s.

## Odd block and exact local sign gate

Start with the detached K4 on vertices 0,1,2,3, only 01 reflected, with reference hol source (−1,+1,0,0). Add the two direct edges 0→4 and 4→1, with source zero at 4. This is a simple graph, with eight edges and five real vertices, ordinary rank four and signed rank five. It satisfies the detached degree equation. The real source mark is sign(x4). The unmarked period is zero by simultaneous reversal of all five normals: the eight real edge factors have even sign while volume orientation is odd.

At the two direct ear times put s=t_04+t_41, α=t_04/s=sin²φ. In the standard closed-surrogate convention for the real edge factors write q1=(x4−x0)/sqrt(t_04), q2=(x1−x4)/sqrt(t_41), then rotate to

    q=(x1−x0)/sqrt(s),   y=cosφ q1−sinφ q2.

The Gaussian ear weight is exp(−q²−y²). A direct two-by-two exterior calculation gives

    d q1∧d q2 = −dq∧dy − q dq∧dφ − y dy∧dφ,
    x4 = (1−α)x0 + α x1 + sqrt(s α(1−α)) y.

On the hol side passivity at site 4 makes the current on both segments identical. Pick the original three K4 cycle rows and the fourth cycle “ear path minus 01.” The latter time row is u[dlog s−dlog t_01], where u is the potential drop from site 0 to site 1. The only dependence on the ear times in the hol cycle Gram is through s: both segments carry the same coefficient column. All other real and hol factors are independent of y and contain no dφ. Therefore only the last term in the ear wedge can contribute to top degree; the first lacks dφ, the second lacks dy. With the mark, its y integration has the strictly positive scalar

    ∫_{R} y exp(−y²) sign(x_mid+σ y) dy = exp(−x_mid²/σ²),
    x_mid=(1−α)x0+α x1, σ=sqrt(s α(1−α))>0.

This elementary integral follows by splitting at y=−x_mid/σ. It also shows the corresponding unmarked term vanishes, without invoking global parity. Passing from surrogate to original real heat time terms multiplies the top contribution by one fixed positive power of two, because the number of real time slots is fixed.

The dlog s column must come from the new hol cycle row: after the ear angular term and dy have been taken, the old real rows carry no ear times, and the old hol cycle rows are supported only on original edges. Expanding on that column supplies u>0 with a fixed orientation sign and leaves exactly the old K4 determinant, with voltages now from the ordinary K4 having the extra positive 01 conductance 1/s. At these voltages the passive interior sites 2,3 still have interpolation ratios v/u,w/u with 0<v,w<u. Condition on the old real endpoints x0,x1. Both linear factors of the exact old Wick determinant have conditional mean zero (the same computation as in DISTINCT_ARTICULATION_SIGN_CORRELATION.md). Their covariance is independent of the conditioned endpoints, and has the fixed strict sign established by the Wick polynomial 8 a u(bv+cw)[d(u−v)+e(u−w)]. This remains strict with the new ordinary 01 conductance because both parentheses individually stay positive by 0<v,w<u. The additional real ear multiplier exp(−q²−x_mid²/σ²) depends only on these two conditioned endpoints and is strictly positive. Thus all remaining time and endpoint integrations on the marked odd block have one fixed nonzero sign after Gaussian contraction. Absolute integrability follows by the affine majorant for this compatible low prefix (one may attach a single high root edge to implement the affine chart); the bounded measurable sign weight does not enlarge it. The displayed calculation uses the sign weight only inside this absolutely integrable lower coefficient.

## Gluing an odd and an even block

Attach a second simple K4 using ear vertex 4 as the only common vertex; its other vertices are 5,6,7. Use the same singly reflected reference channel on that even block with its local terminal source on the 4–5 edge. The resulting low graph has n=8 integrated sites, m=14 edges and h=7 ordinary cycles, and is simple. Append one high root edge to any specified low vertex, with real anchor A>0. The two blocks are unbalanced, so both collapse to real height zero, compatible with keeping the root edge high.

The exact radial pullback and orientation formula gives one factor (sign_odd+sign_even)/2 at the shared site. The even block has zero one-mark moment; the odd block has zero unmarked moment and its one mark is precisely the passive ear site. Thus the full localized signed coefficient is the product of the strictly nonzero odd marked block coefficient and the ordinary reference even block coefficient; the surrogate one-half is canceled by the original-measure factor two, up to one fixed orientation sign. This is not a claim of its exact numerical magnitude. Its nonzero value follows from an everywhere one-sign conditional density, not numerical convergence.

For the fully physical image sum, choose bounded even tents supported near zero. With one spanning tree fixed, the seven independent chord signs are an invertible Walsh transform of the 2^7 even-profile-compatible choices of chord labels; the tree labels are determined uniquely by solving the global vertex parity on the rooted tree. All original cutoffs preserve that folding. The fixed signed coefficient just proved nonzero implies at least one physical labeling has nonzero complete localized coefficient. As before, the only possible nonvanishing whole-site low set is the entire low graph: an edge touching the fixed positive root is incompatible or forces a forbidden nonzero height, a free affine coordinate is killed by the tent limit, multiple unbalanced detached components violate the joined-block rule, and the connected full ordinary/signed low ranks 7 and 8 force m=14. This gives a physical nonzero complete inward lower chain for some fixed assignment and all sufficiently small positive widths. No specific assignment or quantitative width is asserted here, and no rank-nine single-label switch conclusion is drawn.

The exact symbolic replay check_detached_odd_ear_mark_gluing.py verifies the rotation wedge and graph degree. The old symbolic K4 Wick determinant replay supplies the conditional sign used above.
