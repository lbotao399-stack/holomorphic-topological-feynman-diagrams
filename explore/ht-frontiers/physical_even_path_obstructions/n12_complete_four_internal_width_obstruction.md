# Four original added internal Schwinger widths integrated completely

For the strict twelve-loop graph with **four** cross-cut two-edge paths on the old return edge (0,4), the actual signed moving-cutoff function is not ordinary algebraic-dlog after independently integrating all four original added internal widths over (0,∞), with their crossing leaf widths and all other exterior widths fixed. This is not only a fixed relative-coordinate integral. It does not certify an intermediate amplitude with exactly three such widths integrated and the fourth held, any further original crossing-width integral, or the final full period.

## Fixed physical source and the four-dimensional measure

Use the same normalized old fixture as in the [two-path complete-integration result](../physical_ten_loop_obstruction/full_added_internal_widths_secondary_obstruction.md): old internal/active scale 1000, distinguished edge fixed, old crossing widths 1 except t04=c0=1/1000, and each of the four new crossing leaf widths fixed at 1. All source data are fixed by the constant two-side potential and its cut-tree current. The four new internal widths t_i are the ones integrated over (0,∞); strictness, crossing-tree saturation and signed origin of the Wick tensor are exactly the previously certified four-path single-return physical family.

Set a_i=1/(1+t_i), s=Σa_i, and u_i=a_i/s. The exact Schur/Wick factorization in the full four-dimensional positive domain is
```
s^5 (product u_i^(1/2)) K_s ds du1 du2 du3
```
in induced orientation, where K_s is the **full signed** active function, independent of the u_i. The domain is 0<s<4, u_i>0, sum u_i=1 and su_i<1. For 0≤s≤1 the whole simplex is allowed, and its exact multiplier is s^5 Γ(3/2)^4/Γ(6)=π² s^5/1920. For 1≤s≤4 its actual multiplier is the same positive Dirichlet weight restricted to the truncation, not replaced by the full simplex formula. Write it M4(s); it is bounded by the full simplex multiplier on the compact range. Its detailed closed form is not needed. The honest source does not change with either s or the relative splits because it depends only on fixed crossing widths and the prescribed cut potential.

Put b=c0/(1+c0 s). All four original internal widths are covered by b∈[1/1004,1/1000] with the inner simplex domain as above. The old active determinant is A_b; x,y,z remain positive independent internal coordinates and the cutoff w remains moving. As in the two-path proof, all coefficients of det A_b in x,y,z have a positive compact lower bound at fixed positive w (Gram determinant minors of independent active internal marks). The actual signed degree in each is at most five, denominator power 15/2, so the uniform positive-germ bound is |K_s|≤C product_{u=x,y,z}(1+u)^(-5/2). The same uniform argument with the w-slope Gram minors applies on compact upper-half-plane approach segments. Together with bounded M4 and the exact determinant normalization this proves absolute convergence and Fubini for the four full original widths, including their infinite ends. The signed analytic continuation uses the same common finite endpoint contours and z tail O(z^-5/2) as certified below, not an analytic proxy for the integrated graph.

## Literal incidence and held/active data

The original ordered directed edge list (each pair is tail, head) before Schur reduction is:
```
(0,4),(0,6),(0,8),(1,2),(1,5),(1,7),(1,9),(2,3),(2,6),(3,5),
(4,7),(4,9),(5,6),(5,8),(6,7),(8,9),(3,4),
(0,10),(4,10),(0,11),(4,11),(0,12),(4,12),(0,13),(4,13).
```
The cut side is A={0,1,2,3,8,9}; the other side is {4,5,6,7,10,11,12,13}. The four integrated original widths are on (4,10),(4,11),(4,12),(4,13), each over (0,∞). The new crossing leaves (0,10),(0,11),(0,12),(0,13) are all held at 1. Other crossing edges are (0,4) held 1/1000, (3,4) held 1000 as the original distinguished edge, and (0,6),(1,5),(1,7),(2,6),(3,5),(4,9),(5,8) held 1. The active x,y,z,w edges are respectively (0,8),(1,2),(2,3),(5,6), with actual times 1000 times the corresponding coordinates, and w is the moving cutoff after x,y,z integration. The remaining old internal held widths on (1,9),(4,7),(6,7),(8,9) all equal 1000. The comparison of the n10/n12 secondary relative coefficient pairs is in one and the same old effective quartic basis at w=1, after nonzero rational normalization of the representatives. Its nonzero determinants modulo each good prime certify independence of those two classes in that *single* two-dimensional de Rham space, not independence of two elliptic curves or of their numerical periods.

## Exact physical secondary relative differential on the inactive part

The strict signed N_b after factoring the four new a_i contains the old eight by eight block C_Iᵀadj(A_b)C_I; each mixed old-new column is b times the fixed adjugate vector C_Iᵀadj(A_b)C_e (up to the harmless oriented row convention); each off-diagonal new-new entry is −b det(A0). This is the same exact rank-one return identity as in the two-path calculation, now contracted as a twelve-mark Hafnian. All six Gaussian covariance pairings give physical precision exponent ν=15/2. Each entry of this factored numerator is at most affine in b; hence the numerator has b-degree at most six. None of this substitutes a scalar period for the signed graph numerator.

The original two physical monodromies, taken on uniform common contours of the effective b range, yield the same type of signed R(w,b)/√q(w,b) coefficient, now using ν=15/2. After changing ds and the fixed return determinant factor, the inactive s≤1 part is the exact relative elliptic differential
```
eta_w = (1/b−1000)^5 R(w,b) db / sqrt(b q(w,b))
```
times a nonzero fixed constant. Its relative quartic b q is the same curve as for the fully integrated two-path example; the signed N_b and resulting differential are different. The true residue powers give common denominator L1^11 g^16 for R. Counting at b infinity gives R=O(1), using degree six in the marked numerator and degree one in each active form plus g degree two. Consequently eta is second kind: finite poles only at quartic branch points, and regular at infinity. Its rational b denominator including the simplex weight is b^5 L1^11 g^16 (degree 48), and the physical quartic Hermite reduction has 50 unknowns. The exact sample check uses at least 51 regular nodes so the cleared degree≤50 identity is verified without underdetermination.

At w=1 the ranks are 50 at both primes, and the nonzero relative affine basis coordinates are
```
1000003: (173660,864753)
1000033: (155696,596741).
```
The corresponding j_w′ values are 135484 and 496642, as in the same two-path relative curve. Compared in the common relative quartic basis to the two-path result, the two actual classes are linearly independent at w=1: determinants 862392 and 662841 at the two primes. This is independence of signed de Rham classes in one curve, not a claim of two independent elliptic local systems here.

## Whole-range contours and tail cancellation

The fixed original two based contours pass exact no-contact checks over all b∈[1/1004,1/1000], with the same first radius 10^-10, first z detours, second radius 10^-9 and sixty unsubdivided Bernstein positivity approach checks. In particular the s integral can be exchanged with the powered original logarithmic monodromies exactly as in the two-path full-integration proof, with uniform finite loop powers canceling algebraic first-pinch terms pointwise. The full b range is positive and compact, and the uniform z^-5/2 tail applies to this actual numerator of degree five with exponent 15/2. Local endpoint branches were already fixed by the physical upper germ and do not depend on the signed source coefficients.

Now use the two secondary **single** endpoint loops at s=0, where b=1/1000, for two distinct moving branch labels. The inactive piece has the same smooth quartic and fixed endpoint geometry as previously, so the difference of oriented relative-chain variations is a nonzero compact cycle modulo 2. Its eta period is non-Liouvillian by the exact nonzero rank50 relative class and nonconstant modulus. For the entire tail 1≤s≤4, b∈[1/1004,1/1001]; the only raw secondary w poles are roots of g and L1, with square-root denominator b q. The three real Möbius root bands on that tail exclude all three s=0 endpoint events, exact minimum separation greater than 4.98·10^-15. Use the common upper-half-plane approach and tiny disks at those events. The full actual tail, including its bounded truncated-simplex weight M4(s), is analytic on each disk for every real tail b and can retain its real b contour. Its transported variation is zero. Thus the inactive elliptic cycle period cannot be canceled by the active-constraint portion of the *complete* four-dimensional original integral. Algebraic dlog fields and their branch continuations/differences are Liouvillian and cannot produce that variation.

A closely related source obstruction explains why varying just one arbitrary crossing edge was not used: for a fixed external source the reduced crossing-tree incidence is injective, fixing all pure-cut supported mean currents; a two-side constant potential requires every signed crossing voltage to equal the same potential difference. Holding every other crossing time fixed therefore fixes that potential difference and the selected leaf/return time too. This does not rule out more general fixed-source non-cut contractions, but it precludes reusing this simple saturated-cut factorization under a lone external-width integral. Also, freezing one of the four internal widths and integrating the remaining three would give a low-total multiplier with exponent 7/2, making the zero-total endpoint a ramification point rather than the smooth endpoint used here; the current proof is deliberately for four complete widths.

## Replay A: full primary contours and exact secondary tail bands

Run the [standalone checker](verify_n12_complete_width_contours.py).

## Replay B: actual signed rank50 relative reduction (both primes)

Run the [standalone checker](verify_n12_complete_width_relative_class.py).

## Replay C: direct original-matrix split normalization

The [sample replay](verify_n12_actual_width_split.py) reconstructs the unreduced twelve-loop graph and all twelve marked covariance rows. At each of the two totals s=2/3 and s=5/2 it checks three distinct positive splits for exact equality of the signed normalized Hafnian and of the determinant after the expected split factor. Thus both the unrestricted and the truncated simplex branch have an independent finite-data check on the original incidence, in addition to the analytic general split identity.

Run all three replays with Python, SymPy and the repository `code/` directory on PYTHONPATH. The relative class replay takes each prime as its first argument. Optional: [render the incidence and integration diagram](draw_n12_complete_width_obstruction.py) with Matplotlib.
