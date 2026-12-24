# Standardized exact signed four-time genus-one checker and finite table erratum

This is a sufficient exact harness, not a completeness classification. It detects the specified moving-cutoff ordinary algebraic-dlog no-go in the strict rank-one cut channel. Failed tests are inconclusive except for the exact centered odd parity zero or an identically zero signed numerator. It uses no precomputed graph code: Python and SymPy suffice.

## Erratum and corrected exact finite data

The previous higher-loop scripts contained two separate assignments to the half-integral beta parameter ν. The first was correctly updated to 13/2 or 15/2, but the later modular residue block accidentally retained ν=11/2. This changed the binomial and beta coefficients in finite higher-loop tables. The exact graph, signs, determinant, contour geometry and squarefree curve checks were unaffected. The analytic arbitrary-even existence proof used the correct general ν=(n+3)/2 and the actual verified n=8 boundary anchors, all of which have ν=11/2; it remains unchanged.

The replacement checker computes ν once as (n+3)/2, where n is the loop count and h=n/2. Correct finite signed coordinates are:
```
fixture             rank      mod 1000003       mod 1000033
n8                    29      (841091,228911)   (830726,681570)
single_return_n10     37      (606410,458907)   (725755,610294)
single_return_n12     45      (468997,495373)   (414573,566045)
two_return_n12        45      (336673,466242)   (520146,177744)
```
All higher-loop corrected classes are nonzero and restore the finite physical witnesses. The two-return contour predicate/box is independent of these residues and is unchanged. This does not assert a definite period evaluation.

## Minimal inputs and what is checked

Supply an oriented edge list (index edges distinctly even if endpoints repeat), a two-side vertex cut, the ordered four internal edges being varied x,y,z,w, positive rational Schwinger weights/scales, and a good prime. The supplied code assumes consecutive nonnegative vertex labels and no self-loops. If positive x/y variable scales would introduce an unnecessary irrational square root in L, the program rescales these full integration rays independently to unit scales; this changes only a nonzero constant factor and leaves the z,w geometry intact. The graph orientation enters the canonical rooted incidence matrix. The two-side potential generates its fixed rank-one cut source; the determinant of the crossing cofactor and nonzero current product are fixed nonzero exterior factors. Their sign is not needed to certify nonexactness, and no absolute value is taken in the signed Hafnian.

The ordered graph checks strict deficit one by exact induced vertex counts; each induced inequality implies the edge-subset version by connected components. The crossing set must be a spanning tree (unimodular grounded incidence determinant) and the varying edges internal. For even loop count the checker constructs a *new* crossing-tree fundamental cycle basis directly by solving the reduced incidence matrix, so the proof is not tied to the archived bespoke bases. It reconstructs determinant and adjugate entries on the 16 rank-one corners; the corner matrices are positive definite once the zero-variable corner is checked. Separate affine rank-one dependence makes reconstruction exact. The marked-column shrink identity makes the signed Hafnian degree at most h−1 in every active variable, exactly as required. The strict sign and squarefree tests are those of the proved affine-double-monodromy contour predicate.

The residue block integrates y by its beta factor, rationalizes x, then performs the finite z Taylor residue extraction, with a single source of truth for ν. For n=2h its common denominator bound is L1^(2h−1)g^(3h−2) of degree 8h−5, and the rational de Rham coefficients and S numerator have 8h−3 unknowns. Clearing the physical Hermite identity gives degree at most 8h−4; at least 8h−3 distinct regular w points therefore verify the identity rather than approximate it. The program samples three additional rows and checks consistency. Good-prime rank, squarefree branch and denominator units plus a nonzero affine remainder imply characteristic-zero nonexactness. A good-prime zero is explicitly reported as inconclusive. All chart, residue, and branch conditions here refer to the two nested variations of the moving physical amplitude; no claim is made about its final definite endpoint or eMPL representation.

## Canonical checker

Run as `python standardized_four_time_checker.py n8 1000003` and similarly for either prime and each fixture named in the table. Directly call `audit(E,cut,active,weights,p)` for a new labeled graph; unsupported charts may return inconclusive. Exact coefficients use rational arithmetic and signed modular reductions only.

The [standalone Python/SymPy implementation](standardized_four_time_checker.py) contains the exact checker.

The original-basis replays are updated too. They and the separate incidence-built implementation agree on all three corrected higher-loop pairs at both primes. The earlier coordinate values are superseded, not alternate physical normalizations.
