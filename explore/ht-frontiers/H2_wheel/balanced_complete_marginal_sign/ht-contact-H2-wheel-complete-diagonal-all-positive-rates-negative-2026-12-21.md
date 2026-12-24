# Complete physical diagonal sign of the H2 wheel

**Claim:** \(F(t,t)<0\) for every \(t>0\), for the phase-stripped complete three-dimensional split fibre of the physical projected H2 wheel. This is a full diagonal theorem but not the unweighted graph period or any conjecture of negativity for arbitrary \((a,b)\).

The proof covers two overlapping ranges:
1. \(0<t\le33489/250000\) by a signed degree-25 Taylor polynomial and a positive-real absolute remainder bound, with \(w=\sqrt t\le183/500\).
2. \(t\ge2/15\) by the exact Bernstein diagonal bands and the previously certified both-rates-at-least-ten guard.

The two breakpoints overlap strictly. In the first range the full physical coefficient reconstruction and the absolute bound concern precisely the same normalized fibre \(F(w^2,w^2)/w^4\).

## New real Taylor proof and reproducibility

The all-order incomplete-beta decomposition gives both the complete z beta component and the two necessary endpoint components. The signed replay computes all 26 coefficients from the exact Q source, exploiting only \(x,y\) exchange, simultaneous complement, and the exactly checked equality of the diagonal angular channels \(J_{kl}=J_{lk}\). It uses even rational half-domain bulk integrals; endpoint conic integrals are reduced by exact partial fractions at the two known poles and include the required ordinary boundary terms. The independently known \(t^2,t^{5/2},t^3\) coefficients are recovered. Coefficient bounds use directed rational \(\pi,\sqrt2\), and Bernstein polynomials cover the whole real \(w\) interval with 16 contiguous panels. All 26 signed Taylor coefficients are used; this is not an estimate based on the sign of the first few coefficients.

For the absolute omitted terms, the separate real remainder replay inserts the exact complete-beta and outgoing/incoming kernel decompositions before taking absolute values. After extracting positive polynomial powers, each residual real kernel is a product of \((1+\lambda_j t)^{-\nu_j}\), \(0\le\lambda_j\le1,\,\nu_j\ge0\). The Taylor error sign is fixed separately for this positive kernel; its magnitude is bounded by the first omitted binomial derivative. Split-side \(\lambda_j\) are at most \(1/2\), while the angular side uses at most one factor with \(\lambda\le1\) and one with \(\lambda=1/2\). The angular cancellations through \(t^4\) are checked **before** enlarging the odd angular remainder. Summing the rigorous positive shape moments gives a bound smaller than \(37/1000\) for the normalized Taylor remainder throughout the interval. This is a real-axis bound, not the earlier larger complex Cauchy cap. The signed replay adds \(37/1000\) to its certified polynomial maximum and hard-asserts that the result is negative. The signed Bernstein polynomial upper diagnostic is −0.39393096691439977, while the independently bounded absolute omission is below 0.037; the acceptance itself uses exact rationals.

## Exact replay manifest

- `ht-contact-H2-wheel-complete-diagonal-real-taylor-tail-degree25-2026-12-21-replay.py` (from-scratch physical Q; exact positive-real cap, cold EXIT0).
- `ht-contact-H2-wheel-complete-diagonal-all-small-real-taylor-bridge-2026-12-21-replay.py` (from-scratch physical Q; exact coefficient reconstruction and sign; cold EXIT0).
- `ht-contact-H2-wheel-complete-diagonal-negative-from-2over15-2026-12-21.md` references the three cold-replayed larger-rate scripts [2/15,1/3], [1/3,3], [3,10] and the published rates-at-least-ten guard.

This theorem proves strict negativity of the complete fibre throughout one nontrivial cross-section of the outer-parameter plane. It neither establishes full-domain sign nor removes the physically reweighted pointwise sign obstruction.

All five standalone signed-source replays passed in a fresh independent sequence. The remaining large-rate input is [the already certified both-rates-at-least-ten finite guard](ht-contact-H2-wheel-complete-split-both-rates-at-least-ten-finite-guard-2026-12-21.md).
