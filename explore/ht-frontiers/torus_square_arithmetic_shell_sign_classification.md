# Complete square arithmetic shell sign classification, plus effective rational-rectangle test

At the ordinary square Q=I (not the exceptional sheared square), index a nonempty reciprocal shell by N=p²+n²∈Z_{>0}. Subtract all strictly shorter reciprocal shells exactly (all modes and thresholds). Then the leading physical-minus-real-lateral-average correction from the N-shell is classified for **every** occupied N:
1. N is a perfect square: strictly positive, order ρ^(3/2)e^(−2π√N/ρ), from the vertical axial pair; all other tied orbits lower in algebraic power.
2. N=5m² for some positive integer m: strictly negative, order ρ^(5/2)e^(−2π√N/ρ).
3. All other occupied N: strictly positive, order ρ^(5/2)e^(−2π√N/ρ).
There are no leading-prefactor cancellations on any ordinary square shell. The claim concerns each fixed N as ρ→0, not a uniform large-N asymptotic, and not the sign of the full unsubtracted D.

## Pairing square representations and isolating the only negative family
Without an axis, group p,n>0 into unordered representations {p,n}. If p=n, its orbit has relative S=128/27>0. If p≠n and neither orientation is resonant, the per-orbit dilation formula yields the exact positive pair sum for z=p²/n²:
S(z)+S(1/z)=(4/27)[15(z+1/z)+34]
=(20/9)N(1/p²+1/n²)+16/27.
The identity follows by bringing the two elementary rational functions over z(z+1). Resonance occurs only for one unordered representation, {m,2m}, and therefore only at N=5m², which is never a square and never admits p=n. Its paired coefficient (including the nonresonant reverse orbit) is exactly
25225/1728 − (25/192)(4π m)² = 25225/1728−(5π²/12)N.
This follows by substituting b=1 in the exact p=2n exceptional formula and adding S(1/4)=2476/135; it is strictly negative for m=1,2, when these are the only pairs (N=5 by enumeration, N=20 both coordinates must be even).

For m≥3, distinct unordered representations of fixed N cannot share a coordinate: one positive integer coordinate uniquely determines the other. Thus all **nonresonant** positive pair terms together satisfy
Σ (1/p²+1/n²) ≤ ζ(2)=π²/6,
and their number is ≤√(N/2), by the smaller coordinate. Hence the net coefficient is at most
25225/1728 − (5π²/108)N + (16/27)√(N/2),
strictly negative for N≥45. For a purely rational comparison use π²>9 and √(N/2)≤N/√90<N/9, giving upper 25225/1728 − (5/12−16/243)N, already negative at N=45 and decreasing thereafter. This proves no collection of tied positive representations can undo the resonant negative mode; it is not an isolated-shell assumption or sampled range. In the positive cases the absence of resonance makes each unordered contribution positive. Transfer to the full shell uses the previous per-orbit exact massless/real lateral-average removal and the finite-shell sum, with a strict gap to longer lengths for each fixed N.

## Effective exact test at every rational aspect
If b=B/A>0 in lowest positive integers and a shell has numerator N=B p²+A n² (λ²=N/B), enumerate its finite nonnegative-coordinate representations. A vertical axis representation implies the universal positive ρ^(3/2) leading term. Otherwise add the horizontal relative −122/27 if present, and all mixed per-orbit relative coefficients: rational dilation terms except a possible single resonant p=2n orbit, which contributes its rational part minus a strictly positive rational multiple of π². There is at most one resonant orbit since it would require N=(4B+A)n². If no resonance, the relative sum is rational and exact cancellation is decidable by arithmetic. If resonance is present, the sum cannot be zero because π² is irrational; its sign is decided by rational interval refinements for π² terminating at finite precision. This is an effective sign-or-cancellation test for the first possible ρ^(5/2) shell coefficient, not a guarantee that higher terms vanish when an exact rational cancellation is found. The square classification above is a sharp analytic strengthening where every occupied shell is resolved without enumerating all its representations.

The horizontal-axis correction affects the rational rectangle test but not the ordinary square sign classification: a horizontal axis occurs only on square-index shells, where the vertical power dominates.
