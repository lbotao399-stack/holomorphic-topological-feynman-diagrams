# Exact evaluation of the odd ear-marked block: magnitude 1/84

> **Normalization audit:** Absolute prefactors of articulated assemblies are provisional pending a comparison between the original real Schwinger measure and the closed surrogate. Relative ratios and standalone blocks are separate. See the [index notice](../../../HT_EXACT_REDUCTIONS.md).


Use the signed simple five-vertex K4-plus-ear block of DETACHED_ODD_EAR_MARK_GLUING.md, with reference endpoint source, sole reflected edge 01, direct passive ear 0→4→1, and sign(x4) mark. In the normalized convention of the detached K4 reference, its magnitude is

    |J_odd,marked| = 1/84 = (3/28) |J_K4,reference|.

Its unmarked period is zero. Glued at its ear site to one reference even K4 the normalized signed rank-seven localized magnitude is 1/1512. The local reference sign and the relative projective orientation are fixed as in the odd-ear determinant proof, but only the magnitude is asserted here.

## Reduce to two conductances and the ear split

With old reflected conductance a and C the ordinary effective conductance between 0 and 1 after deleting 01, set c=1/s for the added direct ear path (s=t04+t41), α=t04/s=sin²φ. Write T=a+C+c. The old and new terminal differences are u_old=(a+C)^−1 and u_new=T^−1. Because all old passive sources are zero, the entire three-row old hol determinant scales by (u_new/u_old)^3. The appended hol cycle has dlog s coefficient u_new, since the passive ear has one constant current on its two edges. The ratio new-to-old hol cycle Gram determinants is s(1+c u_old)=s+u_old: the two ear entries have the same cycle column, giving their combined time s, and the ordinary spanning-tree polynomial at the effective added edge increases by factor (1+c u_old). Thus adding the hol factors multiplies the old determinant integrand by

    (u_new/u_old)^3 u_new/(s+u_old)
    = c (a+C)^4/T^5.

The marked ear real wedge calculation left endpoint weight exp[−q²−x_mid²/(sα(1−α))], with q=(x1−x0)/sqrt(s), x_mid=(1−α)x0+αx1. Completing the square reduces its exponent to −c[x0²/α+x1²/(1−α)]. As in the prior proof the conditional covariance of the old K4 Gaussian Wick factors is independent of the endpoint coordinates, so this simply multiplies the old endpoint Gaussian mass by the determinant ratio described next. Relative to the old block, the two additional normalized real heat factors contribute π^-1. The real wedge has exactly one additional real time slot (3 instead of 2), so the conversion from closed heat surrogate to the original real heat wedge contributes a further factor 2. There is no ∫e^−y² dy normalization left from the new real ear coordinate: its marked integral was ∫y e^−y² sign(x_mid+σ y)dy, already evaluated to the displayed endpoint weight.

Put S=x0+x1, Δ=x1−x0. Their old independent Gaussian precision entries are a,C. The new determinant, after adding the marked endpoint weight, is exactly

    a C + c(a+C+c)/(4α(1−α)).

Indeed the precision adds c/[4α(1−α)] on both diagonal entries and has off-diagonal c(2α−1)/[4α(1−α)] up to the arbitrary sign of Δ. Thus the new-to-old endpoint Gaussian mass ratio is

    G = sin(2φ) sqrt(a C) / sqrt[sin²(2φ) a C + c T].

There are no additional source or ratio dependencies: all remaining five-edge factors are the same reference measure as previously integrated.

## Elementary evaluation

The old scalar reflected-edge integration gives ∫ C³/(a+C)^4 da=1/3. Multiplying its pre-integrand by the displayed hol ratio and real mass ratio, and using dlog s=−dlog c in absolute magnitude, leaves the exact odd-to-even ratio

    (6/π) ∫_{a,c>0} ∫_{0}^{π/2} C³ G/T^5 dφ da dc.

It is independent of C>0. Use proportions ρ=a/T, z=c/T, t=C/T=1−ρ−z. The positive Jacobian is C²/t³ and the prefactor becomes t² dρ dz. The φ integral of G is

    ∫_0^{π/2} sin(2φ) sqrt(ρt)/sqrt[sin²(2φ) ρt+z] dφ
       = atan sqrt(ρt/z),

by w=cos(2φ). At fixed t the remaining ρ integral is (1−t) times ∫_0^1 atan sqrt[t x/(1−x)] dx. Integration by parts gives that last integral as (π/2) sqrt(t)/(1+sqrt(t)): differentiate the arctangent in x and use ∫_0^1 dx/[sqrt(x(1−x))(1−(1−t)x)]=π/sqrt(t), which follows by x=sin²θ. The entire dimensionless integral therefore becomes

    (π/2) ∫_0^1 t^(5/2) (1−sqrt(t)) dt = π/56.

The resulting ratio is 3/28 and the claimed magnitude follows. The arithmetic and transformations are checked in check_detached_odd_ear_exact_period.py.

## Consequence for an explicit finite width

The physically image-summed rank-seven glued graph has 2^7 parity-compatible assignments. By the inverse Walsh transform, at least one actual physical assignment has localized magnitude at least the fixed signed magnitude 1/1512. The finite-width high-pivot estimate applies with E=15,n=8,h=7 and source norm at most four; its integer constant has H=5405400, B=899 and C_bound<10^159. Therefore 0<δ/A≤10^-330 gives error <10^-6, preserving nonzero for this (not identified) physical label. The exact 1/1512 is the fixed signed localized magnitude only, not the value of a given physical label or finite-width amplitude.
