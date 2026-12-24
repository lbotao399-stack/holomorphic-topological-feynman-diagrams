# Actual eight-loop held-time parabolic class is nonzero

The exact rational inhomogeneous system Du=v has no solution. Here v is the physical elliptic section obtained by the two graph monodromies, not a scalar surrogate. The established finite rational ansatz has 258 unknowns in u0,u1 (see [the rational denominator bounds](held_time_rational_denominator_bounds.md)). Its sample constraints at t=1,...,130 are necessary for any exact rational solution. At p=1000003 their coefficient and augmented ranks are 258 and 259 in 260 rows. Therefore the characteristic-zero coefficient rank is exactly 258 and the characteristic-zero augmented rank is at least 259. This proves inconsistency over C(t), not merely an interpolation failure. It makes the previously verified parabolic class genuinely nonzero. Trace also excludes an algebraic primitive section on any finite base cover: normalized coefficient trace commutes with the derivation and maps a solution back to a rational solution.

## Exact interpolation logic

For each sampled t recover the physical class v0+v1 w by the exact identity
```
R = q S' + q' S/2 + v0 + v1 w,
S = U/(L1^7 g^10), deg_w U <= 26.
```
The two affine remainder modes are genuine independent de Rham classes. The usual principal-part elimination for this second-kind odd form gives such an identity over the fraction field, and its same rational form is valid at the 130 nondegenerate rational t. The code verifies rank 29 for the 29 unknowns (27 numerator coefficients for U and two remainder modes) at each t. Clearing the denominator L1^7 g^10 leaves a polynomial identity of degree at most 28 because q=L1 g cancels the extra factor from differentiating that denominator. Thus 29 distinct regular w points suffice, without treating an approximate or underdetermined fit as an identity. Rank 29 modulo p certifies the rational specialized system is p-integral and that the modular remainder is its reduction. In particular t=1 reproduces the formerly independently replayed physical pair (841091,228911).

Convert to the derivative basis e0=dw/Y,e1=∇_t e0 by exact polynomial inversion q' modulo q. The canonical holomorphic-period equation gives ∇e1=a e0+b e1. Thus the two sampled equations are u0'+a u1=v0_derivative_basis, u0+u1'+b u1=v1_derivative_basis. For each row all denominator inversions are modular units. We do not need or assert a between-sample interpolation degree for v as a t-function: an exact solution would obey these 260 necessary equations, already contradictory.

The modular proof is elementary exact arithmetic. All dense NumPy int64 products and convolutions are bounded strictly below 2^63 at the chosen prime; the largest terms are products of three quantities below 1000003, or sums of at most nine terms with factors below 1000003. Other operations using arbitrary-precision Python/SymPy prevent unsafe intermediate large products. The final operator and numerator bounds still require the derivations in the companion notes, rather than numerical sampling of t.

Scope: this is an obstruction to remaining within rational or algebraic period sections of the same extracted elliptic local system after one moving held-time integration. It neither identifies a specific elliptic-polylogarithm standard class nor evaluates or classifies any fixed-endpoint original graph period.

## Complete replay

Run with SymPy, NumPy and the pinned graph incidence/cycle module on PYTHONPATH.


Terminal checkpoints include:
```
anchor ok
sample 1 2
sample 20 40
sample 80 160
sample 130 260
RANK 130 258 259
```

## Second good prime, rational degree proof, and an independent gauge anchor

The same source also replays at prime 1000033 with the independent assertion on sample(0) equal to (830726,681570). Both coefficient/augmented ranks on t=1 through 130 remain 258/259. All w coordinates used are small, pairwise distinct integers and the denominators were verified as modular units before inversion. Nonzero leading factors and cubic discriminant follow from the tested nonzero pair-resultants and slopes; a modularly nonzero integer/rational factor cannot vanish over Q. Modular ranks guarantee p-integrality at every sampled v calculation independently of any generic rational coefficient reconstruction.

For the rational bound on R, in each exact term write r_h,r_c,r_b,r_d for the powers selected by the coefficient extraction, so r_h+r_c+r_b+r_d=8−2k. Here i,j≤3, k≤min(i,j), and z=−u4/L1, d=g/L1, while b,c have denominator L1 after substituting the shifted endpoint. With m=3−i−j−r_d, the factors contribute signed power of L1 in the denominator bounded by
```
(3−r_h)+(i−k−r_c)+(j−k−r_b)+m+(9−2k) = 7−2k.
```
In particular this bound handles m<0 by retaining the algebraic numerator L1^-m. The power of g in the numerator is m+1, with m+1≥−10. Therefore the common exact denominator L1^7 g^10 needs no cancellations across terms. At generic w infinity, shifted z stays bounded, h has degree≤3, and the total scaling degree of one term is at most 3+3−9+2=−1 (the powers of b,c,d and derivatives contribute 3−2k, canceled in the total by L1^(2k−9)); hence the polynomial numerator has degree≤26. The parallel count in held t has h degree≤4, giving degree≤0 for R at t infinity on the chosen contours. These bounds are rational, not inferred modulo p; at finite t the common polynomial identity keeps the same upper degree.

The following independently verifies the scalar gauge's second derivative at t=1 using direct q-derivatives rather than differentiating the Legendre operator. It is included before the global row loop in the replay. The printed (a,b,g0,g1) values are (315367,153387,129702,996775) and (400455,57798,820780,96108), respectively. The R in this check is the second derivative of dw/Y, unrelated to the physical R.



Every primitive P of a nonzero recovered elliptic cycle period p has homogeneous scalar order exactly three, also over any finite algebraic base extension. The order-three upper bound is obtained by appending a right derivative to the order-two operator for p. An order-at-most-two relation would be A P+B p+C p′=0. Since p,p′ are independent over the same algebraic field (checked by irreducibility for p), A≠0. Thus P is a period of a section given by an algebraic-coefficient combination of v and Dv. Differentiating and continuing the cycle over that base proves Du=v for that section by irreducibility; normalized trace to Q(t) or C(t) would contradict the modular rank witness. No comparable order or fixed arithmetic statement is made for the original graph.

## Exact unipotent rank two

The Picard–Vessiot group of the primitive operator acts in the solution basis (1,P1,P2) by the affine group G_a² ⋊ SL2. Restriction to the period solution field (generated by the p_i=P_i′) is surjective onto SL2 by the Picard–Vessiot restriction theorem. Its kernel is a closed SL2-stable algebraic subgroup of the two-dimensional vector group. In characteristic zero such a subgroup is linear (the multiples of each of its points are dense in its spanning line), so by irreducibility it is zero or the full vector group. If zero the group is isomorphic to the reductive SL2 and its three-dimensional solution representation has an invariant complement to constants by complete reducibility. That two-dimensional complement consists of shifted primitives and admits a monic order-two operator over the base: the Wronskian formula is invariant under a constant change of basis and hence under all differential Galois automorphisms. This contradicts exact order three for every primitive. Therefore the kernel is full. Surjectivity and the full kernel then imply the entire semidirect product, with unipotent radical of dimension two. In particular this is a genuine nontrivial unipotent extension of the recovered elliptic system, not a claim that a specific standard elliptic-polylogarithm representation or any definite endpoint arithmetic has been found.

## Cold support and determinant audit

The x,y,z,w hafnian degrees ≤3 used by the reduction are exact, not characteristic-p observations. The four adjugate entries in any hafnian monomial are polynomial affine in held h=t−1 by the single-edge rank-one update, so each coefficient has held degree ≤4. The integer replay below verifies at h=0,1,2,3,4 that the hafnian has 256 nonzero entries, with maximal degree (3,3,3,3) in x,y,z,w. Every candidate degree-four coefficient therefore vanishes identically over Q by interpolation, even if omitted by a finite-field sparse map. This also certifies the held degree≤4 used in the fixed-contour infinity calculation. No sparsity hypotheses about the rest of the normalized physical family follow.

For those contours at held infinity, normalize by x=1/t. The limiting polynomial x³q has all three finite roots distinct and nonzero affine slopes (and its fourth branch point is the fixed fiber infinity). Pick fixed representatives supported in the complement of these roots; the limiting coefficients L1/t and g/t² are uniformly nonzero there. Thus the d=g/L1 and L1 inverses used for the rational R degree estimate truly have their expected unit Laurent leading coefficients on the contours. The finite t pole estimates separately use the regular coordinate s=1/w at slope collisions. Near a simple nodal pair the holomorphic vanishing period tends to a nonzero value proportional to the nodal differential residue, so the dual holomorphic period's logarithm has nonzero leading coefficient by the trace-two nontrivial transvection. No claim about physical p_van's limiting value is needed for that determinant calculation.

The determinant character has no algebraic twist: for the canonical holomorphic period gauge the Legendre Wronskian transforms to
```
W_t = const · h_pref² λ' / [λ(1−λ)].
```
The multiplier h_pref is an algebraic square root, but its square is rational; W_t itself is rational up to a nonzero constant. Accordingly the scalar quadratic twist at held infinity acts by −I with determinant +1, and the exact Picard–Vessiot statement is SL2 over C(t), not merely an assertion about its identity component after eliminating a nontrivial determinant character. The formula also gives order x^5 in the t-derivative gauge at infinity (h_pref² has order x³, λ' has order x², λ and 1−λ are units).

For any finite algebraic extension L/K of the characteristic-zero held-time function field, all embeddings into a normal closure commute with the extended derivation, because the derivation of an algebraic element is uniquely determined by differentiating its separable minimal polynomial. Thus normalized trace commutes with both derivative and rational connection matrix. This remains true in ramified coordinates and sends an L-valued solution to a K-valued solution; it needs neither a single-valued analytic branch nor any assumption about the singularity type on the cover.

Exact integer support replay:

## Differential Galois group

For a basis of recovered cycle periods, choose moving primitives \(P_1,P_2\). The order-three operator has solution basis \(1,P_1,P_2\). Its Picard–Vessiot group is contained in the affine group \(\mathbb G_a^2\rtimes\mathrm{SL}_2\) and maps onto \(\mathrm{SL}_2\) by differentiation. The kernel is an algebraic additive subgroup invariant under the standard two-dimensional action, hence either zero or all of \(\mathbb G_a^2\). If it were zero, complete reducibility for \(\mathrm{SL}_2\) would split off the constant line. The invariant complement would give a rational order-two Wronskian operator killing two primitives, contradicting the minimal-order result, which already allows additive constants. Therefore the group is the full semidirect product. The determinant of the underlying second-order system is trivial: its Wronskian is rational up to a nonzero constant, also in the physical cyclic gauge. These statements concern the extracted moving family, not the definite graph amplitude.

## Replays

With the repository `code/` directory on `PYTHONPATH`, run `python held_time_global_extension.py 1000003`, `python held_time_global_extension.py 1000033`, and `python held_time_exact_hafnian_support.py`. The rank script uses NumPy and SymPy; the support script uses exact integer arithmetic via SymPy and the repository graph class. Expected modular ranks: `258 259` at both primes.
