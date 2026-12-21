# Exact bounded rational-rectangle shell check

For reduced positive integers A,B≤80, set b=B/A and index each occupied reciprocal shell by N=Bp²+An². We covered every shell with 0<N≤10⁴min(A,B). A vertical pair dominates positively when present. For other shells, let L count mixed orbits from p,n>0, and let H indicate a horizontal pair. The first possible coefficient vanishes precisely when

`30N² Σ p_i^−2 +(160L−61H)BN−312B²Σ p_i² = 0`.

This follows by substituting z=Bp_i²/(A n_i²) in the [corrected all-orbit dilation formula](torus_torus_all_rectangular_mixed_dilation_and_resonant_exception.md) and adding the corrected horizontal relative coefficient −122/27. The term 'axis' here means an actual complete reciprocal pair. The horizontal-only cases are immediately nonzero.

The [exact replay](torus_corrected_rational_shell_cancellation_replay.cjs) enumerates 3,931 aspects, 19,475,801 occupied shells, and 18,850,752 nonvertical shells with at least one mixed orbit. All mixed orbits, including p=2n, are included. Exactly 124 candidates survive modulus 10007, and none of those survive modulus 10009. The denominators p_i² are invertible for both moduli, so a rational zero would pass both. The output was independently rerun and matched exactly. No absence claim is made outside this finite domain.
