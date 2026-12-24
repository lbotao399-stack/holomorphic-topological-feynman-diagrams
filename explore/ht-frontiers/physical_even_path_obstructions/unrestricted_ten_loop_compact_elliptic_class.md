# Nonzero compact class of the actual unrestricted n10 τ(z)dz

Verified at (p=1000003): 47 exact rows and rank46, compact pair (714319,395639), with the additional row exactly consistent. This is a good-prime nonexactness certificate; it does not require assuming any congruence represents a characteristic-zero numerical period. This nonzero class is the arithmetic input for the [actual moving-cutoff obstruction](unrestricted_eight_widths_physical_moving_cutoff_obstruction.md).

At w=1 let e(z)=ℓ_y(z) with ℓ the rational x/return cross (sqrt(1000) excluded). Let U(z)=d1(0,z)e(z)−d1_y(z)ℓ0(z)=e(z)d1(y_ℓ,z), y_ℓ=−ℓ0/e. The compact curve is Y²=q=eU. Both exact replay and factoring give distinct finite branch roots, cubic degree3. Choose √d1(y_ℓ)=U/Y locally. With τ the actual residue of ρ(y,z)dy on V=+√d1, define R=i√1000 τ/√d1(y_ℓ) and F=U R, so η=F dz/Y=i√1000 τ dz. This is only a fixed nonzero algebraic normalization of the recovered physical differential.

## Bounds from D^5 and the actual x,y Taylor formula

The proved signed D^5 cancellation gives common D power h+3=8 at m=2, ν=19/2 including the Gaussian 3/2, b degree≤6 and every old active coefficient individually degree≤7. For each x Taylor term with b power n≤6, x monomial p≤7, and Taylor index j≤min(n,p), the x residue coefficient is proportional to
```
z_(n,p)(y,z) · ℓ(y,z)^(2j−17) · d1(y,z)^(15/2−n−p)
           · d0(y,z)^(p−j) · a1(y,z)^(n−j).
```
Here log coefficients from differentiating the a half-power are known rational factorial products; every z_(n,p) is polynomial of degree≤7 separately in y,z. This formula follows by x*=−d0/d1, a*=−1000ℓ²/d1 and choosing √a*=i√1000 ℓ/√d1. Consequently ρ=(i√1000)^−1 P(y,z) d1^(-11/2)ℓ^−17 with P degree≤20 in each y,z. Indeed a term's cleared degree is at most 7+(p−j)+(n−j)+(13−n−p)+2j=20. Extract y Taylor degree16 after translating y=y_ℓ; the binomial derivative of d1 is included, and both independent prior anchor residues are recovered (p=1000003: 520717; p=1000033:477406).

Initially this gives F denominator e^15 U^21. Refine at the two U factors:
```
Ux=804407604400600 z+1003201598399 where a1(y_ℓ) vanishes,
Ud=1340345007669667000 z+1337671338669667 where d0(y_ℓ) vanishes,
U=−15000000000 Ux Ud.
```
These exact associations are verified by polynomial remainder in the geometry checker. Near either U root write t=y−y_ℓ(z), ε=z−z0; d1(y_ℓ)=O(ε) simple, and at Ux, a1(y_ℓ)=O(ε), at Ud, d0(y_ℓ)=O(ε). The Taylor operation on the displayed term has order 16−2j in t; taking any derivative in that distribution can worsen the corresponding ε bound by at most one. At Ux the total exponent of τ is bounded below by 15/2−n−p+(n−j)−(16−2j)=−17/2−p+j≥−31/2, and at Ud analogously ≥−29/2. Multiplying by Y restores a half power. Thus the actual F denominator divides
```
D*=e^15 Ux^15 Ud^14  (equivalently e^15 U^15/Ud up to constant),
degree 44.
```
At e=0, U is a unit and y_ℓ=−ℓ0/e grows at most e^−1. The coefficient of t^k in P(y_ℓ+t,z) has order at least k−20. Since d1(y_ℓ)=U/e and d1_y is regular, the t^(16−k) coefficient of d1(y_ℓ+t)^(-11/2) is O(e^(11/2+16−k)). Their product is O(e^(3/2)); the external factor e^−17 from ℓ(y_ℓ+t)^−17, then multiplication by Y=O(e^(1/2)), give at worst a pole of order15 for F. Thus this final finite branch pole is also controlled without extrapolation. There are no other finite poles. At infinity y_ℓ=O(1), e has degree1, d1(y_ℓ)=U/e has degree1 with nonzero leading coefficient, and the degree≤20 Taylor formula gives τ=O(z^−5/2). Hence η is regular at infinity, F=O(z^−1), and D*F polynomial degree≤43. All finite poles lie at ramification and η odd under Y→−Y, so residues vanish. It is genuinely second kind.

## Exact Hermite test, good reduction and modular transport

For an exact second-kind form the unique odd primitive is S(z)Y. At a finite branch point, differentiation of a term with S pole order k yields scalar leading coefficient proportional to 1/2−k and an η pole of the corresponding order, so D* is an upper denominator for S. At infinity odd primitive regular implies S=O(z^−2); we use the conservative denominator ansatz S=N/D*, deg N≤42. For a two-class Hermite normal form one must allow S=O(z^−1) rather than S=O(z^−2): z dz/Y has an order-two pole at infinity in local t=1/√z, so the compensating primitive may have a simple pole in t. Accordingly the full quotient uses deg N≤43. The coordinates are
```
F=q S′ + q′S/2 + c0+c1 z.
```
The exactness-only primitive image fits in the **43** monomial columns of degrees 0,…,42. The full compact reduction uses **44** monomial columns of degrees 0,…,43 and the 2 remaining basis modes, which are independent over characteristic zero, but the proof will also exhibit an invertible **modular** maximal minor of the complete matrix. Multiply through by D*: all polynomials have degree≤45, so 46 distinct valid rows establish the identity mod p; at least 47 rows supply an extra check. If complete column rank46 holds modulo p, a rational coefficient vector fitting the equation is p-integral by selecting the resulting unit pivot minor. In particular a nonzero mod-p compact pair cannot be a fake obstruction due bad denominators. Conversely rank or fit failure is a computation/bound issue and does not establish nonexactness. Characteristic-zero exactness would admit rational coordinates by solving the finite rational system, and nonexactness after any finite algebraic extension follows from normalized trace.

The portable checker evaluates the actual signed full n10 source directly for each requested z using modular b interpolation (7 coefficients), modular x interpolation (8), and modular y interpolation (21), with validation extra nodes under FULLCHECK. It includes both independently pinned old x and y z=1 signed residue anchor checks. The exact e,U coefficient polynomials are also checked against the graph output at every z row.

The JavaScript arithmetic is exact modular integer computation, not floating interpolation: p≈10^6, each multiply is reduced modulo p before any further large factor, and intermediate integers remain below 4p²<2^53. The large exact old e,U coefficients enter the final solver through BigInt reduction. Bézout signs and the actual old incidence-derived C are separately pinned by exact SymPy replay. The number of z nodes is 47 including one extra rather than the conservative earlier 59 because the two U branch pole orders have been proved locally as above.

## Primary exact receipt and portable independent replay

z=47 was rerun with FULLCHECK (2 extra b samples per x, 1 extra x per y, 3 extra y) and gives e=873949,U=169646,F=62059,R=308308,y_ℓ=995645,d1(y_ℓ)=122867. Together with the first 46 rows it yields rank46, compact pair (714319,395639), and zero further row. Fullcheck per node ~47–50 s and standard ~30 s with one V8 CPU. Static matrix solve is effectively instant. The exact rank and Θ denominator proof transfer nonzero coordinates to Q; p2 is an independent verification, not logically required to establish nonexactness.

### Complete p1000003 valid 47-row JSON array

[All 47 exact modular rows](unrestricted_ten_loop_compact_class_p1000003_rows.json).

### Sampler CLI

Use the signed sampler. Run node sample_unrestricted_ten_loop_compact_class.js 1000003 1 47, or node sample_unrestricted_ten_loop_compact_class.js 1000003 47 47 check to verify assigned extra residue. One signed row prints as JSON per line; independent subranges can be pooled. The pinned old incidence-derived C is explicitly embedded, with provenance in prior SymPy graph/strictness replays of the same fixture. The code uses exact modular integer arithmetic within <2^53.

[Standalone Node.js program](sample_unrestricted_ten_loop_compact_class.js).

### Solver CLI

Save static or rebuilt rows as array rows.json; run node solve_unrestricted_ten_loop_compact_class.js rows.json 1000003. The two compact coordinates need the full infinity compensator, which is included (old provisional 43+2 system intentionally not used).

[Standalone Node.js program](solve_unrestricted_ten_loop_compact_class.js).

## Verified physical consequences and scope

1. For the actual full positive path/return plus x,y integrated graph with z moving (w=1), first take the actual local z_d variation. Its derivative for the moving-z primitive is algebraic plus a fixed nonzero scalar times τ(z) log W(z), by the signed genus-two-letter proof. Take a further loop about a divisor of W on a common cover containing W,Y and the hypothetical word-field alphabet. Power returning loops as needed. All algebraic coefficients return, and the derivative of that continued difference is a nonzero constant times τ dz. The pinned meromorphic derivative-of-word-field lemma for algebraic functions of algebraic dlog words would force exactness of this second-kind pullback, contradicting compact nonzero class via normalized trace. No coefficient extraction from numerical periods is used.
2. For the stronger actual n10 with **eight fully integrated, independently unrestricted original Schwinger widths** (five return/path and old x,y,z), w remains moving. Apply the exact physical two based w loops and two compact endpoint exchange comparison in the linked moving-cutoff proof; the only missing class input there is now established. On the moving smooth cubic, τ(z,w)dz is nonzero generically by specialization at w=1, and the resulting compact cycle is nonzero modulo 2. Nonconstant j and SL2 compact monodromy make that period non-Liouvillian; algebraic contributions cannot cancel it. Thus actual F(w) and its moving-w primitive are outside ordinary algebraic-dlog/MPL even over finite covers. No fully definite final w period, eMPL classification or numerical irrationality conclusion is asserted.
3. This certificate alone is a ten-loop result, not an assertion for every even graph in the family.

An independent cold execution recomputed **all 47 source rows** in three disjoint ranges. The first 46 matched the immutable table exactly and the last row matched the full-check value. The recomputed array gave a unit pivot rank of 46 and the same nonzero pair ((714319,395639)). The rank plus the rational degree bounds exclude exactness in characteristic zero; the two residues are finite-field coordinates, not approximations to the period.

## Independent second good prime

All 47 signed source rows were generated at p=1000033 in a separate source run. The [immutable second-prime data](unrestricted_ten_loop_compact_class_p1000033_rows.json) give rank 46, compact coordinates (665996,443894), and an exact zero extra-row residual. The source and compact normalization are unchanged. Independently at the parent level, the exact final solve was replayed and both z=16 and z=47 were regenerated from the signed graph, including the extended nested degree checks at z=47. All coordinates in both rows matched exactly. The first prime above was independently regenerated for all 47 rows.

Run `node solve_unrestricted_ten_loop_compact_class.js unrestricted_ten_loop_compact_class_p1000033_rows.json 1000033`; use `node sample_unrestricted_ten_loop_compact_class.js 1000033 47 47 check` for the heldout. This corroborates the characteristic-zero nonzero class; it is neither floating-point agreement nor an arithmetic claim about a fully definite period.
