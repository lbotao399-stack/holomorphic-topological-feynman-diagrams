# Double-tip bridge: exact final p² tensor coefficient, no weight-three channel

For the previously oriented double-tip-bridge H=T=1 graph, with centered internal weights A,B and p=(x+w−y)/2, the remaining contact is
     
    Λ(AB z_p²) = i π^(19/2) [17/45 − π²/35].
     
This follows from the exact p² master J_p by Λ=+i(4π^(17/2)/15)J_p and the evaluation
     
    J_p = π [17/12 − 3π²/28].
     
The computation below performs the required endpoint cancellations explicitly. In particular the apparent weight-three log×atanh term reduces by elementary integration by parts; no ζ(3), π² log 2, or other weight-three channel survives.

## Exact elementary integrand from finite rational recurrence

Start with the audited rational/log master for J_p, in its form after z=1−s². Let r∈(0,1), L=log r, T=atanh r, and use the four shape moments there divided by π. Applying the finite recurrence for I_(k,j)(r)=∫₀¹s^(2k)/(1−r²s²)^j ds to its three polynomial numerators gives the following **grouped** formula:
     
    7 J_p/π = ∫₀¹ { 
        −12 L T/r³
        + [−9/4 + 2/(r+1) − 2/(r−1) +12/r²] L
        + [−8/r+4/r²+40/r³−48/r⁴+12/r⁵] T
        + 4−12/(r+1)+12/r−44/r²+48/r³−12/r⁴ } dr .
     
For reproducibility, the separate exact SymPy check below constructs all three numerator polynomials from the four audited shape moments, performs the finite I_(k,j) integrations purely in Q(r)[L,T], and verifies these four rational coefficients by polynomial cancellation; it makes no numerical integral or simplification assumption. The grouped integrand is interpreted using one common endpoint truncation.

## Analytic endpoint cancellations

First integrate the product coefficient −12/r³ against LT by parts, using 6/r² as antiderivative. This adds boundary 6LT/r², subtracts 6T/r³ and subtracts 6L/[r²(1−r²)]. The updated coefficient of T is
     
    −8/r+4/r²+34/r³−48/r⁴+12/r⁵.
     
Its antiderivative, chosen to vanish at r=1, is
     
    Q=−8L−4/r−17/r²+16/r³−3/r⁴+8 .
     
A second integration by parts adds boundary QT. Combining the log and rational terms gives the completely explicit identity on any truncated interval:
     
    7J_p/π =
       [ (6L/r²+Q)T ]_0^1
       + ∫₀¹ [−(9/4)L + 6L/r² + 6L/(1−r²)
                 +4−24/r²+32/r³−9/r⁴] dr ,
     
where the right side is a common limit, not individually convergent terms at zero. At r=1 both factors before the divergent T vanish linearly, so the upper boundary is 0. At r=ε the full boundary has expansion
     
    (6L/r²+Q)T = −3/ε³+16/ε²+(6log ε−18)/ε+4/3+O(ε|log ε|).
     
The antiderivative for the rational part is 4r+24/r−16/r²+3/r³, and that for 6L/r² is −6(L+1)/r. Subtracting their lower values and the lower boundary cancels all inverse powers and log-over-power terms: the 1/ε numerator is −6log ε+18 +6log ε+6−24=0. The finite lower-boundary contribution is −4/3. The finite contributions from the other elementary terms are +9/4 for −9L/4, −6 for the upper value of the L/r² primitive, and +15 for the upper rational primitive. Lastly
     
    ∫₀¹ L/(1−r²) dr = −Σ_(n≥0)(2n+1)^−2 = −π²/8,
     
by absolute summability of the termwise integrals. Therefore
     
    7J_p/π = −4/3+9/4−6+15−3π²/4 =119/12−3π²/4,
     
which proves the announced exact value. The product LT contributes no higher transcendental weight once its rational coefficient is integrated by parts.

## Complete tensor in the independent centered sectors

The graph symmetries reduce the quartic testing space to AB times the three core quadratics z_y²,z_(x−w)²,z_p² and the symmetric cubic-arm sector AB(A²+B²). The proven values in the fixed orientation are
     
    Λ(AB z_y²)     = −4iπ^(19/2)(3π²−20)/315,
    Λ(AB z_(x−w)²) = −4iπ^(19/2)/21,
    Λ(AB z_p²)     = +iπ^(19/2)(17/45−π²/35),
    Λ(AB(A²+B²))   = −2iπ^(19/2)/21.
     
The last is the previously proved 1/2 of the tip quadratic, from the exact short-arm cubic/linear ratio z_q²/4 per arm with its phase-subtracted tails. These four values together with the symmetry projections specify every quartic response of this fixed graph, and all lower/different-phase Taylor orders vanish by the general theorem. This determines only the exterior Leibniz contact in the given orientation, not independently weighted marks or an entry-10 chart.
Equivalently, in the linear coordinates (z_y,z_q,z_p,A,B) defined above, the full contact distribution is iπ^(19/2) times

    {∂_A∂_B [−2(3π²−20)∂_(z_y)²/315 −2∂_(z_q)²/21
                   +(17/90−π²/70)∂_(z_p)²]
       −[∂_A³∂_B+∂_A∂_B³]/126} δ₀.

Here δ₀ is the unit point density in those coordinates, and the factor 2! or 3! in the independent monomial evaluation has been included. This merely restates the tensor table without hiding factorial choices.
