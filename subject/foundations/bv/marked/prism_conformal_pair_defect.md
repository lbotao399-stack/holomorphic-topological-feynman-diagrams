# Pointwise null-conformal covariance and its nonzero contact obstruction

Let K be the complexified special conformal vector with null polarization e=(1,i,0): on position coordinates K z=2z², K u=2zu, K bar(z)=−2u². Since Kz is holomorphic, Lie differentiation commutes with the anti/topological d' differential. For a single displacement from j to i, use z,u,bar(z) for differences and z_m,u_m for the endpoint averages; r²=z bar(z)+u². Then
  L_K F_{ij} = −2(z_i+z_j) F_{ij} − 4d'(u_m/r).
This is the bare geometric one-form identity with F=(u dbar(z)−2bar(z)du)/r³. Directly, K r=2z_m r and the Lie derivative of the numerator is 2z_m times the numerator plus 2u_m d'(r²)−4r²du_m. Multiplying by r^−3 yields the displayed exact form. The holomorphic volume contributes +4z_v per unanchored vertex. With the root at 0 the apparent graph weight is W=2∑(2−deg(v))z_v.

For the selected heat factor H_a=G_a(r) dbar(z)∧du (Gaussian G_a=(4πa)^−3/2 exp(−r²/(4a))), a direct calculation gives
  L_K H_a = −2(z_i+z_j)H_a −2(z_i+z_j)a∂_a H_a −8a d'[G_a du_m].
Indeed L_K(dbar(z)∧du)=2z_m(dbar(z)∧du)+2d'(r²)∧du_m. This correct selected-heat identity does **not** imply conformal invariance of the local contact.

## Exact counterexample to a naive anomaly-free Ward claim
If the Lie derivative of the normalized local contact were simply W times that contact, its pairing on every cubic test S at four loops would satisfy C((K+W)S)=0. This is false in the exact affine elimination system even for fully determined graphs. For canonical ordered graph 02,04,13,15,24,25,34,35,45 with vertex 5 anchored, S=z₀²z₁ gives −4/45 and none of the null directions changes that row. This isolates an actual contact-level obstruction, not a numerical estimate or a failure of the bare one-form identity.

For the triangular prism, 28 of the 35 degree-three monomials have a nonzero affine Ward row. Every one of those rows is a nonzero integer multiple of the same linear expression J=8/45−u−v/3=26/45−12p−q. Example S=z₀²z₁ gives −J. Thus this attempted Ward condition picks exactly the master combination isolated by the interlayer moment; q alone cannot be found from it. There is no assertion that J vanishes, nor that the corrected conformal contribution has already been integrated.

If one tries to integrate the exact edge terms by parts at fixed selected heat time, the ordinary d' variation on the subgraph with the selected mark and replaced edge deleted can receive proper tight contacts. In an induced Laman graph a tight cluster of that subgraph cannot contain either deleted edge internally, since restoring that edge would violate the sparsity bound. In the prism proper tight clusters are pairs and triangles; the odd-loop triangle local contact vanishes. Thus the pair-contraction sector is a promising route to computing the anomaly, but controlling the decorated extensions, smooth marked exact term and scale differentiation, with their signs and potential mixed limits, is still required. The naive pointwise-to-contact step is ruled out rather than assumed.

Append after constructing the exact graph dictionaries POL to replay the nontrivial Ward affine rows:
```python
import math
def wr(E,P,idx):
 power=[idx.count(i) for i in range(5)]
 dg=[sum(i in e for e in E) for i in range(5)]
 coeff=0
 for i in range(5):
  mon=tuple(sorted(idx+(i,)))
  cf=math.prod(math.factorial(mon.count(j)) for j in range(5))
  coeff+=2*(power[i]+2-dg[i])*P.get(mon,0)*cf
 return coeff
for E in G6:
 print("WARD",E,[sum(wr(E,pg[E],idx)!=0 for idx in __import__("itertools").combinations_with_replacement(range(5),3)) for pg in POL])
for idx in __import__("itertools").combinations_with_replacement(range(5),3):
 rr=[wr(prism,pg[prism],idx) for pg in POL]
 if any(rr): print("PRW",idx,rr)

```
For prism top Vandermonde S=(z₀−z₁)(z₀−z₂)(z₁−z₂), one has K S=4(z₀+z₁+z₂)S and (K+W)S=6d_z S, so the Ward pairing is exactly −6J. This test vanishes on every top pair, eliminating all top-edge δ contractions in a pair-defect computation with no derivatives on the pair delta. The scale-derivative probe for selected bottom mark 34 is (z₃+z₄)S, which vanishes also on full bottom shape collapse.
## Fixed-selected-time defects for the prism Vandermonde
At fixed selected mark a>0, use smooth radial cutoff χ of the full 15 real variables, equal to one near zero; use S the top Vandermonde. In Stokes on the substituted edge term g_e=(u_i+u_j)/(2r_e) or the marked-exact term, only ordinary pair boundaries can survive. For finite a a boundary power margin is codim minus twice the number of bare propagators, plus vanishing order of S (inserted g_e is one power better than F). A top triangle supplies three S factors, the bottom triangle loses the smooth mark, any four-set with four bare edges either contains two top vertices and a factor of S or contains all bottom and loses the mark, any five-set has either all top (three S factors) or all bottom (smooth mark), and even the full coincidence has margin at least two. A boundary differential costs one power, so only an ordinary pair at margin one contributes. Independent nested shell ratios preserve these strict margins. The ordinary pair normalized three-real-dimensional delta satisfies d'F = −4π δ³(x) dbar(z)∧du; the constant follows from ∮F∧dz=8πi.

The term a∂_a C_a on quartic probe (z₃+z₄)S tends to zero. This probe is bottom-odd, while the top/rung wedge starts at order b as b→0, so after bottom inversion the shell gains b². The same bounds as in the evenized p proof apply. Radial integration of r² a∂_aG_a(rc) is exactly zero (whereas r²G_a integrates to 1/(4π|c|³)); derivative absolute domination follows from |a∂_aG_a|≤C G_{2a}. The term C_a(S Kχ) tends to zero by selected-contact locality since the test is zero near coincidence.

For finite a a convenient precise sign ledger is as follows. Keep holomorphic volume at the front; write H=G_a(c) dbar(c)∧du_c; U=the ordered bare product of the eight other edges; h=6 the marked edge index, i(e)=index in the list of eight bare edges, and R_e=that list with e omitted. The normalized constant outside these forms is N=(−π^(3/2))(√π/4)^8/[iπ^(19/2)]. Conformal exact terms enter the Ward pairing as +4N(−1)^h∑_e(−1)^i(e)∫ [dz] Sχ H∧d'g_e∧R_e plus +8aN(−1)^h∫[dz]Sχ d'(G_a du_mid)∧U. Integration by parts makes the first into minus its d'χ term and minus the term with H g_e d'R_e; the second becomes minus its d'χ term and plus G_a du_mid∧d'U. Each bare pair defect in a d' product inserts −4π δ³ with the sign of its position in that bare list. This ledger avoids treating q or J as an input to the anomaly.

## Outer cutoff terms: rigorous projection plan and what is straightforward
For the marked-exact cutoff term use aG_a(c)≤C|c|⁻¹ at radial shell support, S top Vandermonde, and the strict ordinary collision margins. Pointwise off c=0 it tends to zero, so dominated convergence removes it.

For the two e terms 35 and 45 in the bottom triangle, their opposite bare-list parity gives (up to the common other factors) the combination g_35 F_45−g_45 F_35 after projection onto c's marked anti directions. The scalar g on either edge is bounded with vertex 5 anchored. When c is a hierarchically smaller displacement than the distance to vertex 5, the combination vanishes linearly in c. Thus the |c|⁻³ majorant is strict in the pair scale. At any larger cluster containing the whole bottom triangle the replacement loses a bottom F, so after G_a≤C|c|⁻³ its margins are strict (bottom triangle degree at most 5 versus codim 6, bottom+one top at most 7 versus 9, bottom+two top at most 11 versus 12 before the S factor). Clusters that do not contain whole bottom already have strict degree or the same pair gain. Dominated convergence then removes their combined d'χ term as well.

For e outside those two bottom edges, only bottom triangle, bottom+one top, bottom+two top can be non-strict after G_a≤C|c|⁻³, apart from the marked-pair scale already improved by the projected bottom wedge. These three all contain the anchored vertex 5. In a shell they can be organized by b=max(|x₃|,|x₄|) and sorted r₀≤r₁≤r₂=top distances to vertex 5. Small-ratio sectors b≪r₀, max(b,r₀)≪r₁, max(b,r₁)≪r₂ correspond to the independent clusters in that chain; if a ratio is not small, merge its scales. The regions are invariant under rotating each nested cluster about the same polar axis and under bottom inversion. At bottom triangle the constant smooth external term vanishes by axial weight −1 and the linear term by inversion; at bottom+one top the constant term has weight ≤−1; at bottom+two top S has one internal holomorphic difference and the remaining leading weight is still ≤−1. Independent angular projections therefore remove the only nonintegrable degrees in these ratios. For strict sectors one can Taylor expand in the smaller relative coordinates while holding separated exterior factors smooth; the scalar radial cutoff and marked heat factor are rotation-invariant, while anti coefficients of d'χ are linear. The nested axial actions commute. A full written joint remainder estimate for all overlapping non-root subclusters is still required before declaring the remaining outside-bottom cutoff sum proved zero. No quotient value is obtained merely from this projection plan.
## Closing the outside-bottom cutoff projection (joint-sector detail)
Work on the fixed annulus supporting d'χ, with χ a function of sum of squared real position norms. Treat e outside the bottom triangle. Keep G_a(c) separate and bound it at the end by C|c|⁻³; keep the scalar radial coefficient in d'χ separate as rotation invariant. On each of finitely many sectors ordered by b=max(|x₃|,|x₄|) and the sorted top radii, make an independent small-scale ratio only when consecutive cluster radii are separated by a fixed factor, otherwise group them. The only potentially nonintegrable mark-containing cluster scales are the root-containing nested subsets B=bottom, B plus first top, B plus first two tops, as well as the marked pair. The shell support excludes full coincidence. Clusters not containing the whole bottom are strict (apart from the marked pair): a four-set with the mark and four edges but not the full bottom is rectangle {0,1,3,4}, killed by its top factor; a five-set not containing the whole bottom has the entire top Vandermonde. All smaller non-mark scales are strict or have their explicit top test vanishing.

On a strict hierarchy, normalize the positions within each comparable-scale block. Cross-block distances involve the smaller coordinates only through the independent ratios and have nonzero normalized leading distance uniformly bounded below (geometric separation). Expand their smooth algebraic numerators and denominators in each small ratio after factoring their homogeneous scale; the convergent series, or finite mixed Taylor remainders, are uniform in the block directions. Any angular near-collision within one comparable block lives in same-scale factors, which are left intact, independent of smaller ratios. Those factors obey the already strict subcluster estimates. The cutoff d'χ has one remaining linear anti coefficient; if it supplies an internal anti leg this is a power of the internal scale, not a zeroth-order term. Thus it does not alter the leading angular character count.

The sector domains and measures are invariant under simultaneously rotating any root-containing nested block about the polar axis, and under inversion of the bottom block. Averaging over these actions commutes (all rotate about the same axis, sitewise; inversion also commutes). At B the independent ratio would have power-law margin −1; the constant term of the exterior expansion averages to zero by weight −1, and its linear term by bottom inversion, as the internal bottom anti volume is already saturated. For B plus one top, the independent ratio would be logarithmic; internal marked and bare edges with their holomorphic volume have weight −1, the external zeroth-order anti components cannot increase it, and an internal d'χ leg brings an extra ratio, so the leading term vanishes. For B plus two top, the independent ratio is again logarithmic after extracting the internal top difference of S. The internal weight −2 is raised by just one by that difference, leaving a nonzero weight; the leading term again vanishes. When the replaced edge belongs to the cluster, its improved radial degree can only relax these requirements. The vanishing concerns each low Taylor coefficient in its ratio with all other ratios held fixed in their sector: all factors exterior to the block are frozen in the required coefficient, so the character/parity argument is exact even with other active scales. Commuting averages jointly remove all forbidden multi-indices. Hence the joint remainder carries the product of the needed gains (two bottom powers and one at each relevant outer scale), rather than just a sum of pairwise estimates.

If the marked pair is hierarchically smaller than the remaining bottom distance, its two projected bare bottom forms share their leading vector and give the separate |c|/b gain; this factor is invariant under all the rotations and is preserved by the cross-block expansions. If not smaller, pair and bottom scales are grouped. This resolves the marked-pair margin independently. The remaining same-scale angular subclusters have strict power inequalities, so the projected shell density is dominated by a finite sum of integrable products of nested scale powers under G_a≤C|c|⁻³. Its pointwise limit away from c=0 is zero, and bottom/axial projections preserve c's norm, so dominated convergence removes the outside-bottom d'χ terms.

Combining this with the previously proved cutoff terms, locality, and vanishing scale derivative gives a signed **pair-defect representation** for −6J via the two sums in the sign ledger, retaining the selected-heat limit of the sum if needed. This establishes a lower-dimensional defect formulation, not a value of J or proof that individual pair terms have an independent compact radial limit. The parity/orbit audit below is an oriented-graph preclassification of those terms, not a numerical amplitude table.
```python
from collections import Counter
from itertools import product
E=[(0,1),(0,2),(0,3),(1,2),(1,4),(2,5),(3,4),(3,5),(4,5)]
m=(3,4); top={0,1,2}
fs=[f for f in E if f!=m and not set(f)<=top]
p={0:1,1:0,2:2,3:4,4:3,5:5}
def rev(e):return tuple(sorted(p[v] for v in e))
ct=Counter()
for f,e in product(fs,E):
  if e in (m,f) or (rev(f),rev(e))<(f,e):continue
  q=lambda a: tuple(sorted(f[0] if i==f[1] else i for i in a))
  F=[q(a) for a in E if a not in (f,e,m)];H=q(m);g=q(e)
  if len(F)!=len(set(F)) or H in F: ct["vanishing orbit"]+=1;continue
  deg=Counter(i for a in F for i in a)
  leaves=[i for i in g if deg[i]==2 and i not in H]
  bottom=[i for i in leaves if i not in top and i not in f]
  cat="parallel to F" if g in F else "parallel to H" if g==H else "detached bottom leaf" if bottom else "detached top/fused leaf" if leaves else "heat-incidence obstruction"
  ct[cat]+=1
  print(f,e,"->",cat,leaves)
print(ct)

```
