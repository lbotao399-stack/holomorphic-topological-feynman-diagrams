# Quantitative upper-only error bounds and actual-family impossibility

The physical upper-exclusive design uses a_i=c−h(i/5)^2, i=1,...,5, with h strictly inside the upper gap. Let A=G c² G_u(c) be the unknown raw prefactor evaluated at the design. The exact leading column-scaled matrix Mκ, κ=h/c∈[0,1], is given in the five-level conditioning note. Below we quantify the entire limiting compact family (not just κ=0), establish a finite checkable perturbation threshold for the physical derivative, and give a deterministic error obstruction using genuine different K5 triangles.

## Exact compact quantitative inverse norms

The derivative-shared-weight Vandermonde integral gives −det Mκ>0. To bound its inverse sharply, expand −det and each cofactor in Bernstein degree 9 in κ. Exact rational check below finds all denominator Bernstein coefficients positive and each individual cofactor's coefficients of one strict sign. Consequently every inverse-row 1-norm is the ratio of a positive Bernstein numerator and denominator and lies between the min/max of their coefficientwise ratios. The five row bounds, in (H,c,A,K1,K2) scaled order, are strictly between
    lower: (1.7,119,1583,3707,4904),
    upper: (9/4,214,3072,10214,17001).
Thus the limiting sup-to-sup inverse norm is at most 17001; mild noise can nevertheless strongly amplify in mere dimensionless units.

For the exact physical scaled Jacobian write Mκ+E. If the physical error is independently certified to obey ||E||∞≤1/34002, inverse perturbation in operator infinity norm gives each inverse-row bound at most twice its tabulated upper value. Indeed (Mκ+E)^(-1)=Mκ^(-1)(I+E Mκ^(-1))^(-1), with perturbation norm ≤1/2. For observation errors in sup norm ≤η the linearized K2 error is at most 34002η/(|A|h^(9/2)); analogous factors follow for the other four coordinates. This defines an explicit evaluable finite derivative certificate; analytic uniform O(h) proves it eventually, but constants of that O term have not been quantitatively enclosed, so no numerical h corner or radius may be inferred. If the same comparison to one fixed central matrix (with fixed central scalings) is verified on a convex local parameter box, the segment integral gives an actual finite inverse Lipschitz bound there; this does not follow merely from checking the central point.

## Deterministic lower bound for the actual K5 triangle family

Unlike an abstract regularity-class obstruction, use exactly the physical shape inverse coordinates (c,K1,K2). Hold H,c,A,K1 fixed and vary only K2 by Δ; adjust raw gain to keep A fixed. This is a smooth actual physical triangle family in the certified inverse neighborhood. Restrict to small admissible Δ so the whole measurement interval [c−h,c] remains upper-exclusive (apart from an allowed endpoint reference). Then the expansion at fixed c gives
    |∂_(K2)Y(a)| ≤ |A| h^(9/2)/8  uniformly over that cap interval,
for sufficiently small h. Proof: in the exact integral the K2 derivative of the exponent is t²/2+O(t³); on a small analytic compact the exponential multiplier times this derivative has absolute value at most (9/16)t². The geometry multiplier (1-t/c)²≤1, so the integral contributes (2/9)h^(9/2) times 9/16=1/8. Analytic derivative bounds exist locally by the physical coordinate inverse; no numeric radius claimed. The actual opening slope at fixed c,K1 is (D_e K1)/J at reference, rigorously in (.00295,.00297) from the directed full raw determinant note. Shrink locally to keep |∂gamma/∂K2|>.0029.

For deterministic raw sup error η, take two such physical shapes separated by Δ=16η/(|A|h^(9/2)) in K2, provided both stay within the neighborhood and exclusive window. Their entire observed upper scan differs by at most 2η; its midpoint is consistent with either shape, even if continuously measured. Their openings differ by at least .0029 |Δ|, so every estimator has worst-case opening error at least .023 η/(|A|h^(9/2)) on this two-point experiment. This is a true physical family minimax obstruction in the small admissible-error regime, not a claim beyond it, and proves the extra inverse-gap penalty cannot be avoided by choosing better sample nodes when no external reference is available. It uses compensable unknown gain; no lower bound is asserted for shape inference with calibrated gain or lower-lobe observations.

Exact rational/symbolic Bernstein checker, standalone Python 3 + SymPy, independent exact replay passed:

Run `python 88-check-upper-only-quantitative-conditioning.py` with SymPy for the exact Bernstein inverse-row guard. The finite physical derivative perturbation condition must still be checked at the proposed window.
