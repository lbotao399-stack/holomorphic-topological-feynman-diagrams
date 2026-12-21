# W6 fourth physical fibre: exact comparison to the relative bar transfer

Scope: the generic t=t03 fibre after x=t02,y=t12,z=t23 (all later physical resistances positive and generic), in the frozen signed W6 projector with gauge t01=1. This gives a formal, weight-two comparison for ONE fibre, not the full filtered ordinary-MZV lift. No numerical fitting, new residue grid, or motivic injectivity is used.

## Input and relative one-variable transfer

Use the rational post-third identity from period_w6_four_edge_exact_endpoint_and_nonzero_weight2_symbol.md and its generic continuation in period_w6_fifth_edge_affine_map_and_weight3_target.md. Write the third integrand as R₃(t)+Σ_i G_i(t)log g_i(t) with a,d,g,h,j rational in later variables, and b=g+h, c=h+j, f=g+j, ad=gc+hj. The affine factors are
  L=b+dt, J=a+jt, K=a+ct, E=a+ft.
The exact log arguments are g₁=(b/a)K/L, g₂=EK/(aLt), g₃=(b/a)E/L. These normalize g₁(0)=g₃(0)=1 in the original positive variable. Let ρ_i be the residue of G_i(t)dt at the L pole. Its only other possible simple residue is −ρ_i, at t=0 for i=1,3 or at J=0 for i=2, from G_i=O(t^−2). A rational exact differential times a weight-one log lowers the total to at most one after relative IBP: the boundary term has weight one and the derivative term is rational. This exact-form removal is Stokes in the relative one-variable bar, not a comparison based on real period equality. Thus only the two displayed opposite simple residues matter at this fibre's maximal weight.

Put D(z)=−I(0;1,0;z) in chronological GPL notation. Use the actual physical tangents t at 0 and 1/t at ∞, and matching log products of leading units after reparametrization. Brown’s simple pole appends the corresponding one-form. The resulting elementary kernel in the relative word algebra is, for α>0 and β≥0,
  K(α,β)=FP ∫_(0)^∞ log(t+β)dt/(t+α)=−(1/2)log²α−D(1−β/α).
Proof: set x=α/(t+α); log(t+β)=logα−log x+log(1−(1−β/α)x), dt/(t+α)=−dx/x. The endpoint is x=α/(T+α) for original upper cutoff T. Removing powers of log T (not log x at tangent 1) gives the exact −(1/2)log²α; the remaining term is precisely the appended dlog x word. The rational scaling of the endpoint tangent contributes its Kummer log and has already been included. In particular β=0 yields D(1)=ζ₂, no exceptional convention.

For α=0,β>0, split log(t+β)=logβ+log(1+t/β), so the formal primitive is logβ log t−D(−t/β). Direct inversion of the two dlog words along t/β=1 then (t/β)↦β/t gives D(−x)+D(−1/x)=−ζ₂−(1/2)log²x. Its integration constant is 2D(−1)=−ζ₂ from the algebraic distribution change z↦z² in Li₂, evaluated at z=1. All identities are geometric path pullbacks/shuffle with explicit tangents. Thus K(0,β)=(1/2)log²β+ζ₂; K(0,0)=0 with matching physical tangents. The simple no-log integral is FP∫dt/(t+α)=−logα for α>0 and 0 for α=0.

Most importantly the folding identity has a direct formal path proof, not a numerical relation: express D(1−x) along the path u:1→x by z=1−u, giving −I(1;0,1;x). Under z=1−1/u the two forms pull back as ω₁→−ω₀ and ω₀→ω₁−ω₀. Hence D(1−1/x)=I(1;0,1;x)−I(1;0,0;x). Summing gives −I(1;0,0;x)=−(1/2)log²x, with no arbitrary constant. Both paths start at D(0)=0, including at the standard positive tangents. Therefore all the identities used to fold the t output are identities of formal relative GPL expressions.

## The three folded functions, with all products/constants accounted

Let l=b/d, m=a/j, x=a/c, y=a/f. For i=1 or 3 the normalized argument is (l/X)(t+X)/(t+l), with X=x or y. Brown's simple transfer at t=−l minus t=0 gives
  −log(l/X)log l + K(l,X)−K(l,l)−K(0,X)+K(0,l)
  = −D(1−X/l)−(1/2)log²(l/X)
  = D(1−l/X).
The two K(0,⋅) Tate terms cancel exactly. Since bc=ad+h², bf=ad+g², this is Φ₁=D(−h²/(ad)) or Φ₃=D(−g²/(ad)) respectively.

For i=2 transfer at t=−l minus t=−m; the log argument has constant cf/(ad) and four logarithms exponents +1,+1,−1,−1 on t+x,t+y,t+l,t. This gives
  log(cf/(ad))log(m/l) −D(1−x/l)−D(1−y/l)+D(1−x/m)+D(1−y/m)−D(1−l/m).
The log-square terms of K cancel because +1+1−1−1=0; at β=0 both ζ₂ occurrences are identical, so they cancel between the two pole evaluations. There is no hidden constant from an unnormalized Kummer logarithm. Now
  1−x/l=h²/(bc), 1−y/l=g²/(bf), 1−x/m=h/c, 1−y/m=g/f,
  1−l/m=gh/(ad), log(m/l)=−log(bj/(ad)).
This reproduces the complete Φ₂ including its sign and its variable log product. In particular taking only a symbol modulo products at this point would be insufficient for the next fibre; this proof retains them. Thus the Brown relative dlog transfer yields exactly Σρ_iΦ_i as the degree-two part, within formal path identities, not merely after evaluating real periods.

## Common Brown tangent check for this fibre

The exact generic Dodgson lower-letter atlas (period_w6_lower_letter_and_filtered_transfer_checkpoint.md) identifies four nonzero affine pole parameters of the t fibre, namely the factors governing the full relative calculation, with the same unit leading magnitude v under the lex exterior degeneration. In particular l,m,x,y have ratios tending to 1 with unit leading terms. In these formulas every D argument tends to 0, and the product log(cf/(ad))log(m/l) has zero regularized constant (the second factor vanishes as a positive power and the first grows at most logarithmically). Thus each folded Φ_i has **zero degree-two constant** at the Brown far tangent, before multiplying the rational residue coefficient ρ_i. This statement is about the unit kernels, not about the whole product ρ_iΦ_i; a rational ρ_i pole can expose subleading terms. In the direct Brown words the same zero constant is manifest after unit-scale specialization and the above exact shuffle folding. This is an actual common-tangent check for one fibre, not an assertion that every later regulator lift has been proved.

This establishes one explicit common filtered relative transfer over the rational outside field. A full ordinary MZV weight≤8 statement would still require repeating or abstracting the comparison for the other moving-endpoint fibres, not just a numeric intersection of coefficient spaces. The eighth modulo-prime zero is not a characteristic-zero result. This packet proves no all-fibre arithmetic statement.

Independent exact Kirchhoff leading-term replay (g in the output monomials is the unpinned **gauge t01**, not the coefficient named g in the formulas). In order a,b,c,d,f,coefficient-g,h,j the leading monomials are (g·v·s·b·c, g·v·s·b, g·s·b·c, g·s·b, g·s·b·c, v·s·b·c, g·v·s·b, g·s·b·c), each coefficient +1; b,c here also denote the physical later spokes. This directly verifies the unit-leading ratios l,m,x,y all equal v, independently of matching the generic Dodgson labels.

The standalone leading-term check is `scripts/period_w6_fourth_fibre_formal_transfer_replay.cjs`.
