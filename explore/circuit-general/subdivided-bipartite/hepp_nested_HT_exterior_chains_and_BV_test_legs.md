# Nested HT exterior chains: exact symbols, cutoffs, and BV test legs

Use the oriented kernel sign convention of hepp_ht_series_ear_exterior_obstruction_and_decorated_transfer.md. Let E be the flat exterior degree-one space spanned by antiholomorphic one-forms and real de Rham one-forms, and let d=dim(E). Write Q*=sum_i ι_{e_i} L_i, where L_i are the signed constant-coefficient metric gradient components. Then (Q*)²=0; heat evolution H_t commutes with Q*, and with all constant external forms and differential operators. Write P_t=Q*H_t.

## Nested-chain identity

Let ω_j be constant homogeneous forms of degree k_j, and let M_ω denote left wedge multiplication. For m intervening insertions and n=m+1 propagator segments, put R=sum_i t_i. Define
D_ω=[Q*,M_ω]_graded=sum_i M_(ι_{e_i}ω)L_i.
The identity on the full exterior complex is
P_(t0) M_(ω1) P_(t1) ⋯ M_(ωm) P_(tm)=D_(ω1) ⋯ D_(ωm) P_R.
Move the heat kernels to the far right, then successively use Q* M_ω Q*=D_ω Q*. The second part of the graded commutator is zero after postcomposition by Q*. This proof preserves the order of the D operators; it does not require even k_j−1 or an additional sign. Reordering these final factors, if desired, carries the ordinary exterior signs. Constant scalar polynomial derivative marks on any arm move through the chain; each source-side odd directional derivative has the expected minus relative to its target-side realization on an oriented translation-invariant kernel. A zero-form constant vertex yields D=0 and kills the full chain.

## Exact survival criterion before external projections

Encode each L_i by its scalar symbol in formal covector ξ and let v(ξ)=sum_i symbol(L_i)e_i. The exterior coefficient is the ordered wedge
W(ξ)=(ι_(v(ξ))ω1)∧⋯∧(ι_(v(ξ))ωm).
The full symbol is W∧ ι_v times the scalar mark symbols and the nonzero heat factor. For v≠0 the matrix W∧ι_v vanishes iff W=0, since it maps a one-form α with α(v)=1 precisely to W. As a polynomial identity the same follows over the fraction field with ξ indeterminate. Therefore the chain survives iff W is not the zero polynomial and no scalar mark is zero. This criterion concerns the full operator, not a chosen source/output component or a color trace. Every ι_v ω lies in the exterior algebra of ann(v), so sum_j(k_j−1)>d−1 forces zero. Repeated equal even-degree forms may also force zero below that ceiling, since the contracted form has odd degree. For example, on d≥3 the pattern e¹∧e² followed by e¹∧e³ gives W=v1 ι_v(e¹∧e²∧e³) and survives; two copies of e¹∧e² vanish. If all ω_j are one-forms, each contraction is a scalar linear polynomial; the surviving factors are exactly the corresponding scalar directional derivative marks. Higher exterior forms instead increase the retained exterior degree by the sum of k_j−1 and generally cannot be recast as scalar marks.

## Exact Schwinger pushforward

For each arm interval [ℓ_i,u_i], write L_i^box=u_i−ℓ_i>0 and T=R−sum_iℓ_i. Flat arm time measure becomes the convolution density
1/(n−1)! sum_(S⊆{0,…,m}) (−1)^|S| (T−sum_(i∈S)L_i^box)_+^(n−1).
This is inclusion-exclusion in a simplex, valid almost everywhere including the n=1 interval when x_+^0 denotes the positive-step function. For two intervening forms and the common arm box [ε,L], write w=L−ε and T=R−3ε; the resulting factor is [T_+²−3(T−w)_+²+3(T−2w)_+²−(T−3w)_+²]/2. On full positive arms with powers t_i^α_i, α_i>−1, substitute t_i=R p_i; the exact factor is R^(n−1+sum_iα_i) ∏_iΓ(α_i+1)/Γ(n+sum_iα_i). These weights multiply the genuinely reduced derivative-marked HT kernel. They are not a rectangular cutoff on R and cannot be dropped when comparing graph amplitudes.

## A gauge BV test-leg realization

At a cubic dg Lie gauge vertex use the graded bracket on form-valued Lie algebra elements, after fixing the cyclic ordering established by the oriented kernel convention. Fix one external test leg to χ⊗a, a degree-one form with a degree-zero Lie algebra element. If the joining field is β⊗b, the sign in the graded endomorphism bracket cancels the wedge-exchange sign, giving
[χ⊗a,β⊗b]=(χ∧β)⊗[a,b].
Thus this cubic test-leg contraction inserts precisely M_χ⊗ad_a. Two ordered test legs give D_χ D_ψ P_R on the geometric factor and ad_a ad_b on color, with the rightmost operator acting first. In sl2, take both test colors H and the propagated color E with [H,E]=2E; the resulting open color coefficient is 4E, not zero. Choosing χ,ψ to encode any two nonzero holomorphic coordinate derivatives gives a surviving exact two-derivative-marked HT kernel with the above three-arm cutoff density. These are prescribed external test legs of the existing cubic algebraic vertex, not extra dynamical bivalent vertices, no assertion of a constant normalizable external state, and no use of background-field quantization. For nonconstant test profiles [H_t,M_ω] generally does not vanish; the local nested factorization therefore does not follow unless that commutator is explicitly controlled. Likewise color closure, exterior projection, or additional antisymmetric diagrams can still kill the term after this kernel-level test.
