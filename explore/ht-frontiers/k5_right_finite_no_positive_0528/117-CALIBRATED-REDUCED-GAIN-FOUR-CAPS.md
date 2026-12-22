# Known reduced gain at the K5 middle-opposite fold: same-five repair, in fact any four levels

Independent exact follow-up to [the actual five-cap collision and sixth-cap repair](115-SMALL-SOURCE-ALTERNATE-REGULAR-FOLD-FIVE-CAP-COLLISION.md). The actual unknown-gain regular fold is taken as already checked there. This proof does not repeat its Laurent sextic/octic check, any wide-five right-onset rank, or canonical η bands.

## Model and physical normalization

Use the phase-free REDUCED real signed cap primitive S_p(a) in the previous small-source fold result. It omits the same cap-independent source normalization factor used when extracting the geometric master curve, and has signed total mass
    −S_p(0)=C_* r² S0+O_{C¹}(r³),
where C_*>0 is universal in this reduced convention, and S0=2+4u+q(6−4u) for chosen middle-opposite apex, r average disk leg radius, j=relative split, q=j²>0, u=sin²γ. The primitive convention sets S_p(1)=0; changing real overall sign or adding constant independent of cap is unimportant for this calibration proof. In scoped measurements
    Y_i=O+G S_p(a_i),
O is arbitrary common additive offset (even complex); G is arbitrary nonzero common complex net multiplier. Here “calibrated reduced gain” means **known |G| exactly in this reduced cap convention**. Its phase may remain unknown. If an instrument gain is known but an additional shape-dependent or unknown common modulus multiplies the reduced curve, that is not this calibration; it remains a freely adjustable nuisance in the fold comparison.

External instrument calibration counts only if all other factors in the reduced cap-independent magnitude are known. A common unit-modulus phase alone never obstructs this proof.

## Four-level extraction and exact amplitude recovery across the fold

Choose any four distinct strictly interior cap levels (in particular any four of the historical five). Set z=(1−a)/(1+a), g=z(1−z²)^3 and U0=(35z−21z^5+10z^7)/24. Form the 4×4 fixed real evaluation matrix E for basis (1,U0,g,g z²). It is nonsingular: the three nonconstant derivatives with the common positive factor (1−z²)² divided out span all quadratic polynomials in z²; Rolle makes the four functions a strict Chebyshev system. Write c=E^−1 Y. Then c_U=G a_U(p), c_g=G a_g(p), c_gz²=G a_gz²(p), since the offset contributes only to constant basis coefficient. Solve shape using three real observables
    (c_g/c_U, c_gz²/c_U, |c_U|/|G|).
The first two eliminate both unknown complex gain and offset; the last restores the scale direction no longer lost after magnitude calibration. At small r, a_U has fixed nonzero sign and |a_U|=C_* r² S0[1+O_{C¹}(r)]. The leading first two normalized coefficients are r² S0 B and r² S0 A; B,A denote the MASS-normalized functions, not physical r² coefficients. The omitted next shape mode is O_{C¹}(r⁴) and can contaminate the four-level extraction only at higher order, so no claim of exact polynomial truncation at finite r.

Use ρ=log(r/r0) and strip r0² per observable row and C_* from the amplitude row. The leading chart is
    (exp(2ρ) S0 B, exp(2ρ) S0 A, exp(2ρ) S0).
At ρ=0, q=1/4 the determinant is exactly
    6125(546u−43)/(108(6u+7)^2),
strictly between 92 and 94 throughout u∈(.316,.318). The exact checker derives it using only the quartic rows and mass prefactor. Actual C¹ convergence in this strict labeled patch then gives a local analytic shape inverse for all sufficiently small positive scales near the actual fold, indeed in a common sufficiently small template neighborhood of that bracket away from boundaries. The raw offset is still arbitrary. The gain phase, if one wants it, can subsequently be obtained from c_U/a_U(p) in the reduced convention once shape is known; the data cannot distinguish an instrumental phase from an unknown common source phase separately.

In particular the two regular physical triangles giving exactly the same unknown-affine *five* readings along a fold fiber cannot give the same FOUR (or same five) with calibrated |G|, even allowing different common offsets and arbitrary common phases. Any four are locally injective via the observables above, so this is stronger than merely changing a selected example's gain. It is a local repair, not global four-level identification across remote shapes. Given unknown common offset, four is the dimension minimum for three shape degrees with calibrated scalar gain and real signed reduced data (even complex phase model yields only three signed affine-increment magnitudes from four aligned samples; phase does not add intrinsic shape coordinates).

## Coalescence / how much gain drift is needed

Fix first two normalized outputs at the turning source and use q along the fold-line parameterization. Let V be the cross of their limiting derivative rows, V_q>0 at the bracket. The limiting derivative of log calibrated scale at fixed first two is
    [2 S0 V_ρ+S0_u V_u+S0_q V_q]/(S0 V_q)
       = 96(546u−43)/[(6u+7)(1428u²+2725u−462)] ∈ (2.54,2.61).
At the finite-r turning source this holds with e.g. relaxed (2.50,2.65) for small enough r by C¹ convergence. To compare this derivative with the ACTUAL colliding five-channel fibers, use the first two normalized FIVE-mode outputs and the FIVE universal coefficient for this calculation; their leading channels are identical, and convergence uses the exact fold graph from its own result. The mass tangent still persists on that graph exactly, not only on a nearby four-level proxy line.

Thus nearby two regular branches of the same five normalized readings have distinct modulus of the universal amplitude, and producing identical raw readings requires a compensating gain-magnitude ratio. More precisely the log gain magnitude difference is minus the log amplitude difference, whose absolute value is (Λ_G+o(1))|q_+−q_-| with Λ_G∈(2.50,2.65) at the finite-r turning point. Since the five-readout fold has q-gap of order √h as the third scaled normalized datum approaches the turning value h→0+, the gain ratio separation also tends to 1 at that square-root order, rather than being bounded away from 1. Perfect calibrated scale removes local coincidence; a fixed nonzero calibration tolerance does not uniformly distinguish arbitrarily close uncalibrated branches by a gain gap alone. Conversely in a fixed small local box an allowed difference of log gains gives a proportional q-gap bound (strict positive derivative). No explicit finite noise radius or remote calibrated collision exclusion is asserted.

Run `python 117-check-calibrated-reduced-gain-four-caps.py` with SymPy. The strict determinant, Chebyshev coefficient span and leading log-scale derivative were independently replayed.
