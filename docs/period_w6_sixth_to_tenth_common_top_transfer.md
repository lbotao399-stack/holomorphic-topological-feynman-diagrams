# W6 sixth-to-tenth top transfers by a single relative Stokes lemma

Scope: exact formal-relative-path comparison of the highest-weight operations after the fourth/fifth explicit fibre proofs. This abstracts the remaining steps without asserting that Brown's numerical constant algebra already comes with the necessary common formal/motivic lift. The independent analytic forbidden-word determination is unchanged; eighth exact zero is still not claimed.

## Relative lemma with physical tangents carried, not silently replaced

Work one affine fibre x at a time, with rational functions over the field of later parameters. Let P(x) be a pure relative iterated-path section of weight k (products allowed), built from rational moving marked points and rational tangential endpoint sections. For such sections, dP is a sum of weight ≤k−1 path sections times rational logarithmic one-forms. To see this, use the total differential of a chronological word: the coefficient of the word with one letter ai omitted is dlog[(a_(i+1)−ai)/(a_(i−1)−ai)]; apply the same rule to a product by Leibniz. Tangential rescaling terms are derivatives of Kummer logarithms times one-shorter words. For our nested sections use this identity one fibre at a time to rewrite shorter words in the next relative path alphabet with formal boundary constants; no numerical value of those constants is needed for the differential filtration.

For a rational one-form r(x)dx, write
  r(x)dx = dQ(x)+ Σ_p r_p dlog(x−p)
over its finite rational poles, where r_p are ordinary Laurent residues. With the same physical endpoint regularization on every term,
  Reg∫ P·dQ = Reg[QP] − Reg∫ Q·dP.
This is a relative Stokes identity: it holds at finite algebraic cutoffs before applying the tangential endpoint specialization, and the formal relative path construction uses the same Leibniz identity. The right-hand side has weight ≤k (the rational endpoint factor has weight zero). Thus the leading transfer in weight k+1 is exactly the linear combination with coefficients r_p of paths with the dlog form appended. This statement does NOT discard products already inside P or assume a numeric zero of any boundary constant.

Under a rational fibre substitution use the transported physical cutoffs in every term. The relevant dlog forms below pull back exactly. Formal words at pushed tangents, even if split differently into products from the conventional unit-tangent display, define the physical simple-channel sections. No assertion that an analytically zero tangent difference is a formal zero is necessary: the same rational coefficient multiplies the whole physical class. When computing the forbidden-word rows analytically the displayed unit kernels with standard ordinary convergence may be used; that separately determines the rational coefficients, and a rational coefficient identically zero annihilates the whole formal physical class, including its products.

## Exact top transfer table for the pinned W6 coefficient

Use physical remaining variables v=t04,w=t45,s=t05,a=t56,b=t06,c=t61 (gauge t01=1), and define
  L₀=1+b+c, M= b(1+c)+L₀(a+s), D=bc+(b+c)a,
  A=c+L₀ a/b, κ=A+Mw/(bs), β=(D+cs)/(bs), γ=c/b,
  d₀=s[b(1+c)+L₀a]+Mw=b s(κ+1), d=d₀+Mv.
The universal normalized ξ,η variables of the preceding notes satisfy ξ=g/h and η=j/h, η(v=0)=∞, η(v=∞)=β. All statements are over the generic exterior field; common positive paths fix the branch. Signs in the last column refer to the physical top in that row.

```
edge x   scalar finite pole locations    leading scalar dlog              pullback/unit endpoints         top sign
v        v=0 and d=0                      dlog v − dlog d                  −dlog(η+κ/(κ+1)), ∞→β            −
w        d₀=0                             dlog d₀                         dlog(κ+1), A→∞                  −
s        s=0 and M=0                      dlog s − dlog M                  −dlog(β+A/(A+1)), ∞→γ            +
a        b(1+c)+L₀a=0                     dlog[b(1+c)+L₀a]                dlog(A+1), c→∞                  +
b        b=0 and 1+b+c=0                  dlog b − dlog(1+b+c)             −dlog(γ+c/(1+c)), ∞→0            −
```

Each row is one application of the lemma. For paired rows the residues are opposite, not numerically fitted:
* v: only v and d divisors after u/t residue because h=bsv and the only normalized Laurent units are d,h. The common v∞ scaling gives O(v^-3) for all three rational prefactors (same signed forest support). Cite full sixth note and its cold audit.
* w: v residue expands d about v=0, introducing only d₀ in w, so there is one finite simple pole and the rational polynomial/exact remainder drops weight.
* s: w residue divides by ∂_w d₀=M; only s and M are left as scalar divisors. The s∞ scaling has F degree≤5 in s because the (56,05) wedge excludes 05, U∼s and the normalized Laurent scalar units remain nonzero, giving O(s^-4). Hence opposite residues.
* a: s residue about zero replaces M by b(1+c)+L₀a, so there is only that finite a pole (b is an outside coefficient at this stage).
* b: a residue introduces ∂_a M|_(s=0)=L₀, giving finite b divisors b,L₀ only. At b∞ normalize T,G,W,V by b; F has degree≤5 since (61,06) excludes 06, U∼b and the profile-normalized Jacobians are units, giving O(b^-4) and the second pairing.

These are generic rational Laurent calculations and independent of period values. Apply the lemma to the fifth exact formal q representatives (period_w6_fifth_fibre_formal_q_transfer.md), without ever exchanging the physical integration order in the formal classes. This gives the formal top of f10(c) as −Σ_i R10_i(c)·U_i^phys(c) for the three recursively defined physical-path classes above. All initial Tate or log products remain inside them. The analytic Fubini/cutoff simplifications in the ninth/tenth unit notes merely give accessible analytic representatives for computing the c-word obstruction; they need not be lifted to prove that an exact rational zero R10 kills its full formal top summand. Thus if Brown’s ordinary transfer and this relative construction are placed in the same formal relative period algebra, the rational det−1 result kills the entire weight-eight pre-final sector at once, not just its indecomposable values.

Open issue kept distinct: Brown's original numerical ordinary-MZV transfer must be upgraded/matched to the common formal relative construction with the ordinary boundary constants; the lower-letter/unit-scale atlas and Panzer homogeneous word specializations give the target map, but no mere numerical period intersection is claimed. This result does not assert exact no-pole for the eighth G3 residue; that is still only modular despite the exact s pole bound.

Independent symbolic replay of all displayed rational pullbacks and physical endpoint limits (SymPy, no numerical inputs). All seven differences returned identically zero and all ten limits matched.

The standalone `scripts/period_w6_sixth_to_tenth_common_top_transfer_replay.py` checks the five pullbacks, two conductance identities, and all ten endpoints with exact symbolic arithmetic.
