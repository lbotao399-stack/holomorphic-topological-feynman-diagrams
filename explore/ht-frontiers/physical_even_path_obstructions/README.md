# Arbitrarily many even cross-cut paths: a strict physical moving-cutoff family

> **Finite fixture replay correction.** The originally printed higher-loop coordinate pairs are withdrawn: a later line in the old replay reset the beta exponent to its eight-loop value. See [the erratum]( FINITE_FIXTURE_BETA_EXPONENT_ERRATUM.md ). The correctly computed eight-loop boundary anchors and the analytic even-family existence proof are unaffected.


This proves an existence family of actual strict physical graph kernels with the specified algebraic-dlog no-go, and provides a separate exact finite 12-loop witness. It concerns the four-variable partial amplitude and a moving cutoff in the last variable, not final periods, all graphs, or arbitrary elliptic-polylogarithm bases.

## Graph, strict cuts and a single exterior source term

Use the actual eight-loop fixture of the previous notes. Keep its crossing-tree edge e=(0,4), and add m even internally disjoint paths of length two between 0 and 4 with private vertices 10,...,9+m on the 4 side. Each added pair consists of a new crossing leaf (0,k) and a new internal edge (4,k), and each added cycle uses (0,4),(0,k),(4,k) with directed coefficients (-1,+1,-1). The source potential is constant on each side, with nonzero difference; use its Laplacian source with the chosen held crossing times. All varied x,y,z,w edges are internal, so the mean current projector, source exponent and all exterior constants are independent of those variables. The enlarged crossing set is a spanning tree and each crossing current is nonzero. There are 8+m internal edges and 8+m cycles, so the exact same signed rank-one exterior selection applies, and there is one nonzero exterior term. The remaining physical Wick tensor is the full signed internal Hafnian of the projected cycle covariance, with no absolute-value replacement. Even m is required for these full pairings.

The graph stays strict deficit one. Adding either one of the two edges of one path to a subset of previously present edges increases rank by one and edge count by one (the path has a new private vertex). Adding both increases rank by one if the two old endpoints were already connected, otherwise by two, and increases edge count by two. Thus the deficit d(P)=2r(P)−|P| increases by 1, or by 0 or 2, respectively, and every nonempty selected path subset without old edges has positive deficit too. The full graph adds rank one and two edges per path, hence stays deficit one. Induction verifies every proper set, not just connected induced sets. Distinction: a one-vertex spectator failed this criterion, whereas these paths do not have to be independent spectators.

## Exact Gaussian and signed Hafnian factorization

Let c be the old crossing edge e's time, let U_e be its old cycle column, A(c)=A(0)+c U_e U_eᵀ the old cycle precision, r_i the sum of the two new path-edge times, a_i=1/r_i and s=Σ a_i. Their return cycle rows give block precision
```
[A(c),      -c U_e 1ᵀ ;
 -c 1 U_eᵀ,   diag(r_i)+c 11ᵀ ].
```
Eliminating the new block gives A_eff=A(c_eff), c_eff=c/(1+c s), and the exact determinant equals (∏r_i)(1+c s)det A_eff. This identity keeps all x,y,z,w dependence in the same old multiaffine determinant with one held time replaced, not merely a limiting shape approximation. Therefore all two endpoint analytic geometry is the old geometry of A(c_eff), up to a fixed positive scaling of precision forms.

Let K=C_Iᵀ A_eff^-1 C_I for the eight old internal marks, V=C_Iᵀ A_eff^-1 U_e, and Z=U_eᵀ A_eff^-1 U_e. Old internal columns have zero new entries since the added cycles use only the return crossing edge and path edges. The mixed block in the old/new cycle-coordinate basis is (c_eff V_i)a_j. The actual marked column of the internal edge (4,j) has new-cycle coefficient −1, so its mixed entry carries the opposite sign. Every surviving matching has an even number of these mixed entries, and hence the displayed Hafnian formula uses the positive-sign convention without changing the signed result; the off-diagonal new-new covariance is κ a_i a_j, where κ=−c_eff+c_eff² Z (diagonal is immaterial for a perfect matching). The old-old block is K. Wick matching therefore gives the exact full marked Hafnian
```
(∏ a_i) sum_{ℓ even, 0≤ℓ≤min(m,8)}
 binom(m,ℓ) ℓ! (m−ℓ−1)!! κ^((m−ℓ)/2)
 sum_{J⊂{1,...,8}, |J|=ℓ} [ (∏_{j∈J} c_eff V_j) Haf(K_{complement J}) ].
```
Use (-1)!!=1. The combinatorial factor selects which new marks are matched to old marks, bijects them to the chosen old subset, and pairs the remaining new marks. This proves exact signed selection at arbitrary m without an exponential new-loop enumeration; the only subset sum has at most 2^8 old-mark choices. If the return-cycle orientation is reversed, mixed signs are absorbed consistently and ℓ is even in every term.

Fix any finite positive times on the new edges. Near c=0, c_eff~c, κ=−c+O(c²), all old matrix entries are regular on the positive original chart. Divide the full marked Hafnian by c^{m/2}∏a_i. Only ℓ=0 contributes to its limit because every term with ℓ≥2 gains order c^{ℓ/2}. The result is (-1)^{m/2}(m−1)!! times the *actual* old marked Hafnian at c=0. The fixed bosonic determinant prefactor (∏r_i)(1+c s) contributes a nonzero scalar after the same normalization, and the source/exterior normalization remains w,x,y,z-independent for every c>0. It may grow as c→0, which is why it is factored out before taking the limit, not treated as continuously bounded. The limiting normalized signed integrand is therefore a nonzero scalar times the actual c=0 old integrand. This argument does not rely on the c=0 graph itself being a positive-held-time physical datum.

## From the boundary anchor to actual finite positive held times

The boundary c=0 *old* determinant is nondegenerate on the four-variable physical chart and has the two verified endpoint signs and strict ratio 0<d(z_b)/d0<1. Its actual old signed de Rham class is nonzero, with corrected rational reduction rank 29 and residues (719840,570836) modulo 1000003 and (597147,961545) modulo 1000033. The independent exact checker below verifies all branch-unit, cubic and sign data. All determinant conditions and distinct roots persist for sufficiently small c_eff>0 by strict inequalities and analytic simple-root continuation. In particular the same upper-half-plane germ, interior c-root detour at the first b-endpoint and isolated second lower L0 log pinch remain valid.

Here is justification that the physical *signed* residue rather than just its denominator also persists. Set h=(8+m)/2, ν=h+3/2. The signed adjugate Hafnian has degree at most h−1 in each varied time by the marked-column rank-one identity (one matrix entry in each matching has no dependence on that edge). After dropping the constant determinant factor and making the above normalization it is a polynomial with coefficients analytic in c even at c=0: each term has the explicit factor c^{m/2}, denominators are only powers of det A_eff and 1+c s, and one may clear to det A_eff^h. At c=0 the normalized polynomial may acquire factors of det A(0), which simply lower the effective physical exponent to the original one. The x/y residue is obtained first by y beta integrals and then the same rational x square-root change. Its log coefficients have powers
```
L^(2k−2h−1) d^(h−1/2−i−j),   0≤i,j≤h−1.
```
Indeed the beta factor is j!/product(ν−k), and the x-residue binomial uses (a−bc/d)^(1−ν+k). The physical tail is uniformly O(z^(h−1−ν))=O(z^-5/2) on compact upper-w sets; the leading z forms remain units by exact slope conditions near c=0. In the separated z jump r=√d the rational integrand is even (the exponent from d and dr is 2h−2i−2j), so r=0 has no residue, the two ±√d_* residues give one log ratio, and Taylor extraction order is 2h−2k. This is the same finite linear log-residue operation on the normalized signed integrand as at m=0; it commutes with taking c=0 at any regular w because it is coefficient extraction around isolated regular divisor coordinates on a compact contour with all normalized denominators unit there. When the c=0 numerator has canceled determinant factors, this operation is on the actual equal integrand, so its result is exactly the old residue up to the same nonzero normalization.

The resulting elliptic differential is R dw/Y, Y²=g L1. Its rational denominator bound is L1^(2h−1)g^(3h−2), and its generic w-infinity order is O(w^-1); these follow by the same termwise counts as at h=5 (subtract a total Taylor order 2h−2k, with d integer exponent h−1−i−j−r_d after factoring the square root). Thus a single sufficiently large Hermite-reduction ansatz works near c=0. At any regular sampled w points, all its entries are analytic and its full column rank at c=0 follows from the ordinary local free principal-part reduction on the smooth cubic; the two affine de Rham modes are independent. Selecting a fixed nonzero minor then gives analytic reduced coordinates near c=0 even when the actual pole orders have dropped there. The normalized residue class has the nonzero old limit and therefore stays nonzero for all sufficiently small positive c (the threshold may depend on m and the fixed finite path times). The doubled physical monodromy and algebraic-dlog word-field obstruction follow by the same argument as the [prior ten-loop proof](../physical_ten_loop_obstruction/), with suitable loop powers closing any finite cover. For every even m the witness is at finite positive held parameters. This is an infinite family of graph witnesses, not a claim of a universal uniform c-threshold or an evaluation of the complete graph periods.

## Independent finite 12-loop check

For m=4, one fixed integer-scale tuple uses old internal times 10^6, old crossing time t04=1 and all other crossing times 10^3, plus new crossing times 10^3 and new internal times 1000000001. In this precise tuple the checker verifies all strict cuts and source tree; the signed polynomial has 1296 nonzero coefficients all positive in its basis convention. For h=6 the rational denominator is L1^11 g^16 with numerator degree at most 42. The actual de Rham systems have rank 45 and reduced coordinates (458428,374112) modulo 1000003 and (704827,675168) modulo 1000033. Both exact contour sign patterns and the strict second-endpoint ratio are checked again. This witness does not rely on knowing the threshold from the preceding existence proof.

## Replay A: old c=0 boundary anchor, run both primes

With the repository `code/` directory on `PYTHONPATH`, run `python verify_eight_loop_boundary_anchor.py 1000003` and `python verify_eight_loop_boundary_anchor.py 1000033`.

## Replay B: finite m=4 witness, run both primes

With the repository `code/` directory on `PYTHONPATH`, run `python verify_physical_twelve_loop.py 1000003` and `python verify_physical_twelve_loop.py 1000033`.
