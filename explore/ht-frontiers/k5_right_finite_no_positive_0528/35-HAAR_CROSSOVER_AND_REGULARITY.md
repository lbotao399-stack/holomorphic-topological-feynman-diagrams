# Universal two-edge Haar crossover and shape differentiability

Scope: the actual canonical right-opening family a_±=(r±e)e^(±iπ/4), apex 0, in its exact pinned prephase full radial-Haar normalization. Near (r_*,0) write p=9/2, r_+(e) and r_−(e)=r_+(-e) for the two analytic onset thresholds, and c=r_+'(0)>0 (directed c in (1.2578167,1.2578214)). Let C(r,e) be the positive analytic coefficient of the principal two folded chart pair, and C_*=C(r_*,0)∈(7.0012e−7,7.0013e−7) (half the right coefficient). The established unfolding gives the exact local identity
    I_+(r,e)=C(r,e)[r−r_+(e)]_+^p+C(r,−e)[r−r_+(-e)]_+^p.

## Universal normalized crossover with geometrically measured splitting

Define mean m(e)=[r_+(e)+r_+(-e)]/2 and signed half splitting σ(e)=[r_+(e)−r_+(-e)]/2. The former is analytic even, m(0)=r_*; the latter is analytic odd with σ'(0)=c and analytic local inverse. Put d=|σ(e)|, r=m(e)+d ζ for e≠0. Then
    I_+(m(e)+d ζ,e)/(C_* d^p)
      = F(ζ)+O(d),
    F(ζ)=(ζ+1)_+^p+(ζ−1)_+^p,
uniformly for ζ on any fixed compact real set including ζ=−1,+1. This uses the exact threshold mean/splitting (not raw detuning) so both activation edges are fixed at ±1 with no moving-edge error; the O(d) is from analytic prefactors only. It is invariant to the leading order under analytic reparameterization of e and positive common normalization after the C_* rescaling. With the full symmetric coefficient 2C_* the universal function is F/2. For ζ>−1 the fraction supplied by the delayed pair tends to (ζ−1)_+^p/F(ζ); for −1<ζ≤1 it is zero, after +1 it turns on nonanalytically. This refers only to positive-part Haar mass, not signed full Haar.

Equivalently for raw comparable detunings r=r_*+a t,e=b t and t↓0, t^(-p) I_+→C_*[(a+c b)_+^p+(a−c b)_+^p], locally uniformly in (a,b). The mean/split formulation is stronger because edges remain exact for finite e. For large positive ζ, universal F=2ζ^p[1+p(p−1)/(2ζ²)+O(ζ^−4)], matching the symmetric-radius regime.

## Differentiability in leg split

The exact two-threshold identity makes I_+ even in e and jointly C^(4,1/2) locally (integer fourth derivatives are Hölder 1/2), but not C^5 across either generic activation edge or at their crossing. In particular at fixed r=r_* the later branch is inactive for every small nonzero e, so
    I_+(r_*,e)=|e|^p D(|e|),
    D(t)=C(r_*,−t)[(r_*−r_+(−t))/t]^p.
The quotient extends positive real analytic at zero, so D is positive analytic and D(0)=C_* c^p∈(1.96539e−6,1.96547e−6). Derivatives j≤4 at e=0 vanish, and the fourth behaves as (945/16)D(0)|e|^(1/2). The one-sided fifth derivative diverges as sign(e)(945/32)D(0)|e|^(−1/2). Thus the shape-axis nonanalyticity is exact, not only an upper regularity bound. At fixed r<r_* sufficiently close, I_+ is identically zero for e in a neighborhood of zero. At fixed r>r_* locally both terms are active and I_+ is real analytic and even across e=0. Along the retuned exact first-onset curve I_+ is instead identically zero, so do not conflate these paths in shape space.

## First nonzero analytic imbalance response above onset

Put δ=r−r_*>0. Exact differentiation where both branches are active gives ∂_e I_+(r,0)=0. Twice differentiating yields
    ∂_e² I_+(r,0)=2 C_* p(p−1)c² δ^(p−2) + O(δ^(p−1)).
The leading coefficient is in (3.48913e−5,3.48922e−5) and p−2=5/2. The terms involving the even threshold curvature and ∂_e C are lower order by one radial power; thus the absolute imbalance susceptibility tends to zero, while relative susceptibility diverges:
    (∂_e² I_+(r,0))/I_+(r,0) ∼ (63/4)c² δ^−2.
More generally fixed even-order e derivatives from the analytic side are dictated to first radial order by the falling factorial of p and the split slope, not by derivatives of the prefactors. This is consistent with the exact C^4/non-C^5 crossover at the critical radial slice. Signed full Haar remains analytic and negative; these derivatives refer solely to its positive-part selection.

Dependencies: [the exact cusp theorem](33-UNEQUAL_LEG_ONSET_CUSP.md) and ht_k5_right_onset_actual_positive_haar_mass_20261222.md. No new quadrature.

## Exact rounded coefficient checker, standard library, EXIT0


Use [the two-threshold cusp](33-UNEQUAL_LEG_ONSET_CUSP.md) to identify the splitting. Replay the rational coefficient guards with `python 36-check-haar-crossover.py`.
