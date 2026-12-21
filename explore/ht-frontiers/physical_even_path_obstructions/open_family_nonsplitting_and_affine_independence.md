# Arbitrary even signed family: open nonsplitting and independent affine extensions

This proof concerns moving held-time primitives of the recovered elliptic cycle periods, not the original signed graph fully integrated over all widths. The parameter τ=t89/1000 is the common held coordinate in the tunable single-return family. The result uses the actual corrected physical signed residues and yields statements robust after any *common* finite algebraic base extension.

## A nonsplit old boundary

Set only c=t04=0 in the pinned eight-loop active graph, before any new paths. This is an algebraic boundary anchor, not itself a claimed positive-held physical fixture. It has the verified smooth original double-contour geometry and physical base de Rham residues at the two primes (719840,570836) and (597147,961545). Its held j derivative and physical cyclic wedge are nonzero (verified previously in the boundary jet replay); hence its elliptic de Rham local system is irreducible with Galois group SL2.

At this boundary, both exact rank-replay commands of the bounded rational test finish:
```
prime 1000003: 130 held samples, 260 rows, coefficient rank 258, augmented 259.
prime 1000033: 130 held samples, 260 rows, coefficient rank 258, augmented 259.
```
Each per-sample physical de Rham coordinate is exact after clearing the polynomial identity of degree at most 28, and has good reduction in the selected prime. Overall this proves no global rational solution to D u=v for the actual boundary physical section. The code is an adaptation of the n8 finite exact solve, with boundary-specific q factors, corrected old ν=11/2 and the independently known boundary anchors. Its necessary samples need not continue the original graph contour far from τ=1: a rational section identity from the verified local germ would hold at every regular sample. The normalized finite-constant trace extends nonexistence to finite algebraic covers.

## Uniform rational denominator bound at any fixed even loop count n=2h

Use the same rational holomorphic-period cyclic basis e0=dw/Y, e1=∇_τ e0, with Legendre root cross ratio λ. Near the effective crossing width c_eff=0, the nine distinct genuine finite nodal points and four separate simple apparent points persist. The exact bilinear atlas gives slopes A_i(τ), pair determinants D_ij, and the degree-four critical polynomial C of λ. The apparent points are smooth, and the Legendre parameter has nonzero derivative in x=1/τ at infinity as in Replay A. These properties persist for small c_eff by nonzero rational coefficient/resultant conditions. The determinant identities for the single-return decoration give this same q at c_eff, up to a constant independent of τ.

For n=2h the signed recovery has R denominator L1^(2h−1) g^(3h−2) and numerator w-degree at most 8h−6, as already proved from the termwise residue. Hence near a fixed finite held node the two colliding fiber factors give possible physical dual-cycle pole order at most k with:
```
g/g nodes, twice:        k=6h−4
g/L1 nodes, four times:  k=5h−3
g slope nodes, twice:    k=3h−2
L1 slope node, once:     k=2h−1.
```
For slope nodes invert the fiber coordinate; the numerator stays polynomial and only the collapsing factor carries the indicated pole. On a fixed lifted contour enclosing the two roots the vanishing-cycle period is holomorphic: no branch factor specializes to the zero polynomial, roots away from the circle remain away, and the physical denominator has no extra held parameter pole there. On a dual path keep distance O(|τ−τ0|) from the two colliding roots on the inner scale; each outer local radius r contributes at most a multiple of r^(-k−1) dr, giving the stated bound. If u solves Du=v, its vanishing period is holomorphic and a sectorial primitive of the dual period grows at most |τ−τ0|^{-(k−1)}. The e0 vanishing period tends to a nonzero value and its dual period has a nonzero log, so the e0,e1 period matrix determinant has order −1. Its Cramer pole bounds for u0,u1 are respectively k−1,k−2. At the four smooth critical points both coefficients have at most simple poles.

At held infinity, scale by x=1/τ. The normalized limiting fiber curve has distinct roots and the original Y has the τ^(3/2) factor, giving monodromy −I. The numerator held degree bound follows from h affine adjugate entries per Gaussian matching (at most h), while the other nested residue factors contribute at most (h−1)−(2h+1)+2=−h powers. Thus R=O(1) on fixed fiber contours avoiding all limiting roots; v-periods are x^(3/2) times analytic, and u-periods O(x^(1/2)) with no constant due to monodromy. The fundamental matrix rows are O(x^(3/2)) and O(x^(5/2)) and its determinant has order x^5, using the noncritical Legendre parameter at x=0. Cramer gives polynomial degrees ≤2,3 at infinity.

Accordingly define
```
B0 = D12^(6h−5) (D13 D23)^(5h−4) (A1 A2)^(3h−3) A3^(2h−2) C
B1 = D12^(6h−6) (D13 D23)^(5h−5) (A1 A2)^(3h−4) A3^(2h−3) C .
```
These have degrees 40h−30 and 40h−39 respectively. A rational solution would have coefficients P0/B0,P1/B1 with polynomial degrees ≤40h−28,40h−36, yielding 80h−62 unknowns. For h=4 this is the actual boundary test's 258 columns. The higher-loop estimate is a bound and does not require that the physical poles actually reach these orders. The vanishing local residues and monodromy −I at infinity also show that any obstruction in this chamber is parabolic, rather than a local residue obstruction.

## Openness for each fixed even family member, despite growing ansatz

Fix any even number of added paths and finite positive path times. The precise signed Schur/Hafnian normalization divides by the leading power of the return width and a spectator scalar, together with the exterior factor, all independent of τ (the varying width is internal). Thus at c=0 its normalized physical section is a nonzero *held-time constant* times the actual old boundary section; arbitrary τ-dependent multiplication would not preserve nonsplitting and is not invoked. The normalized residue extraction and Hermite coefficients are analytic jointly in c,τ on regular patches near the boundary, as in the prior family proof. The known polynomial q factors, critical points and λ gauge are analytic there as well. Thus every column of the bounded ansatz, its D derivative, and v evaluated on any fixed finite list of regular τ values depend analytically on c near zero.

At c=0, restrict D to the polynomial-coordinate ansatz just defined **with that member's potentially larger h**. Its homogeneous kernel is zero since a nonzero rational horizontal vector would give an invariant vector in the irreducible old SL2 local system. Its image does not contain the boundary v because the boundary test excluded rational solutions of *any* pole orders. Therefore the augmented list of 80h−61 rational vector-valued functions at c=0 is linearly independent over C. A finite list of rational evaluation points and coordinate projections witnesses this: a nonzero rational vector cannot vanish at all rational regular points, so selecting points successively strictly decreases the finite-dimensional kernel until it is zero. Choose a nonzero square minor of this finite evaluation matrix. Its entries are analytic near c=0 (the selected poles stay avoided), so that same minor stays nonzero for all sufficiently small c>0. This is a proof of nonsplitting for each even physical family member, even though only the old boundary finite rank was computed. It does not assume that the old 258 test rows suffice for bigger h, and supplies no effective positive bound uniform in loop count. A distinct rational width can be chosen within each member's nonempty interval and within the prior puncture-separation chamber.

## Full product of affine extensions and exact scalar order of sums

For each selected finite positive member, the nonzero physical v and its covariant derivative span the rank-two elliptic module, with Picard–Vessiot group SL2 by the earlier boundary-cyclicity proof. The nonsplitting means no rational u (even after finite trace descent). A moving primitive of a nonzero recovered cycle period consequently has exact order three: a lower-order relation would express it as an algebraic-coefficient combination of p,p′, forcing Du=v by irreducibility and continuation of its nonzero cycle. The solution space (1,P1,P2) gives an extension whose translation kernel is an additive algebraic submodule of the standard two-dimensional SL2 module. It is not zero by the same complete reducibility argument as n8/n10 and hence is all Ga². Thus each group is Ga²⋊SL2.

For k distinct effective widths in the certified puncture-separation chamber the semisimple joint projection is S=SL2^k, even on a common finite base cover. Let G be the joint Picard–Vessiot group of the primitive operators and U the kernel of G→S. It is an algebraic subgroup of the sum of the k two-dimensional translation groups. Over characteristic zero it is linear, and conjugation through the surjective S action makes it an S-submodule. These k standard modules are simple and pairwise nonisomorphic as S-modules; therefore U is a direct sum of some of them. If one were absent, the restriction map G→that full individual affine group, known to be surjective by Picard–Vessiot restriction, would kill U and factor through the semisimple group S. A semisimple group cannot surject onto a group with a nontrivial additive radical. This contradiction shows U is the entire translation product. Hence
```
G = product_{i=1}^k (Ga² ⋊ SL2).
```
It does not require an independent choice of additive constants for different primitives; the constants are fixed as a common one-dimensional analytic function space. For a sum of one moving primitive of a nonzero flat-cycle period from each system, the derivative orbit spans all 2k elliptic cycle directions. A single-side translation of a chosen nonzero primitive gives an arbitrary nonzero constant difference, so the differential-Galois orbit span has dimension at least 2k+1. The least common left multiple of the order-two elliptic operators, composed on the right with a derivative, gives an upper bound 2k+1. Thus the scalar order is exactly 2k+1, including after common finite algebraic base change. This is a functional obstruction, not a numerical period relation or a claim about the original finite graph endpoint.

## Replay A: exact old boundary q factors and cyclic gauge locus

With the repository `code/` directory on `PYTHONPATH`, run `python verify_boundary_gauge_and_puncture_bands.py`.

## Replay B: exact old boundary nonsplitting rank

Run each prime as argv 1000003 or 1000033 with the pinned graph incidence/cycle module. The gauge-anchor block independently checks the Legendre gauge against the direct second derivative of dw/Y.

With the repository `code/` directory on `PYTHONPATH`, run `python verify_boundary_nonsplit_at_two_primes.py 1000003` and `python verify_boundary_nonsplit_at_two_primes.py 1000033`.
