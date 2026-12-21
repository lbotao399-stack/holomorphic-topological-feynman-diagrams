# Integrating the last weighted leaf mean by compensating the old return, at fixed source

For the actual two-path ten-loop graph, a four-dimensional full positive conditional fiber in five original widths (old return plus four path widths) admits exact ordinary-dlog obstruction after all four independent coordinates of that fiber are integrated. The held condition is specified below. The physical source is fixed, not transported with the widths; there is no common radial scaling and no claim about the unconditioned five-width integral or the fully definite graph period.

## Original widths, fixed source and admissible compensation

Use the ordered graph, cut, and old four active coordinates (0,8),(1,2),(2,3),(5,6) of the [finite single-return ten-loop fixture](full_added_internal_widths_secondary_obstruction.md). In the common normalized scale, old internal/active scale is 1000 and the distinguished (3,4) width is 1000; other held old crossing widths besides the return equal 1. The old return is e=(0,4), width c now allowed to vary. On path i let g_i be the crossing leaf width on (0,k), t_i internal on (4,k), r_i=g_i+t_i, a_i=1/r_i, s=sum_i a_i, and g=(Σa_i g_i)/s. Hold reference values ξ=1000, g0=1. The **held condition on original widths** is
```
ξ = 1/c − s(g/g0−1).
```
The physical source is the fixed divergence of tree flow j0: both new crossing leaves have 1/g0; the old return carries ξ (oriented A→B); the other old crossing edges have the usual fixed unit-potential cut values; all internal flows of j0 are zero. Use no topological source and no word insertions. This is a single fixed source at all points of the conditional fiber, not an injection chosen after seeing actual c or g.

Write the actual cycle precision in the old plus m-return-path cycles as
```
M = [ A(c),          −c C_e 1ᵀ ;
     −c 1 C_eᵀ,      diag(r_i)+c 11ᵀ ] ,
```
where C_e is the old cycle column of the return. The fixed-source mean is exactly y=j0−CᵀM^-1 C T j0. In its old cycle part CTj0=(c ξ−1)C_e, and in new row i it equals −c ξ+g_i/g0. Set z_i=a_i(g_i/g0−1). By the held condition Σz_i=s(g/g0−1)=1/c−ξ. Then direct multiplication gives
```
M(0,z) = ( (cξ−1) C_e ; −c ξ+g_i/g0 ).
```
Hence all old internal mean currents vanish, all old crossing currents except the return remain their fixed values, and the return mean is y_e=ξ+Σz_i=1/c. Every new midpoint's sum of incoming currents stays its fixed charge 1/g0. This is an exact computation at each physical positive point; no unphysical new source or signed path approximation enters.

## Source wedge, precise coefficient and four-dimensional coordinates

Use the [general physical whole Schwinger form](../../../papers/unified/sections/s02_kernel.tex) Ω=det(M)^(-3/2) Pf(−½ dM M^-1∧dM)∧∏ψ_r at κ=0. Change new path widths to (r_i,g_i) in the full old projective face before taking any conditional coefficient. The precision is independent of all g_i in these coordinates; thus every dg_i must come from the current wedge, occupying its new cycle direction with fixed coefficient 1/g0 by midpoint charge conservation. The old current wedge now has exactly the old crossing slot pattern, with dc coefficient 1/c for the return (the distinguished old face is fixed). Hence any dc term in the Pfaffian is excluded by the source wedge, and the other marked Pfaffian slots are precisely the old internal edges and new dr_i. This proves the actual coefficient is the same full signed marked path Hafnian as previously, with the extra old return current factor 1/c. It is not a scalar proxy for a changing-source amplitude.

Put q_i=g_i/r_i∈(0,1), v=Σq_i=gs, u_i=a_i/s. The independent coordinates before conditioning are (ξ,g,v,u_1,...,u_(m−1),q_1,...,q_(m−1)), with q_m=v−Σq_i. The change c→ξ at fixed g,r has absolute Jacobian c². Taking the coordinate coefficient first and then holding ξ does not pull a top form back to an identically zero lower form. On this positive fiber
```
0<v<m,   u_i>0, Σu_i=1,    0<q_i<1, Σq_i=v,
b=c/(1+c s)=1/(ξ+v/g0),
g>bv,    s=v/g,    1/c=1/b−v/g,
r_i=1/(s u_i),    g_i=q_i r_i,    t_i=(1−q_i)r_i .
```
These formulas are invertible on the positive domain; at m=2 there are four independent coordinates (g,v,u1,q1). This is a full positive domain conditioned by ξ in the five original widths, not all five axes independently integrated. g really varies, and c compensates; g0 is instead a fixed source reference parameter. The determinant/mean decomposition is nonradial (other old edges remain fixed).

The signed path Hafnian still factors ∏a_i with the active part depending only on b,x,y,z,w; the exact determinant is (∏r_i)(1+cs) det A_b. The old return factor 1/c together with c² gives c, so the entire active-independent measure after previous split-coordinate transformations is proportional to
```
s^(m/2) c (1+cs)^(-3/2) (∏u_i^(-1/2)) ds dg du dq .
```
Replace s by v/g with the positive Jacobian 1/g. Then the displayed scalar becomes b v^(m/2) g^(-1−m/2) sqrt(1−bv/g)·∏u_i^(-1/2). The full g integral at fixed v,u,q is exact: z=bv/g maps (bv,∞) onto (0,1), giving factor b^(1−m/2) B(m/2,3/2). At g→∞ the original scalar has integrable g^(-1−m/2); at g↓bv (where c→∞) its square-root factor vanishes and gives integrability. Integrating u and the full q slice then leaves, up to positive fixed beta/Dirichlet constants, the exact signed active coefficient
```
b^(1−m/2) B_m(v) dv * K_b,
B_m(v) = Σ_j (−1)^j binom(m,j)(v−j)_+^(m−1)/(m−1)! .
```
For m=2 this is min(v,2−v) on the complete 0<v<2. The v→0 end is integrable (linear vanishing for m=2); similarly v→2. All other active-time absolute convergence and common contour estimates follow from the same compact positive b interval and signed polynomial degree bound as before. In particular these are actual full positive conditional integrations, not just integrating an averaged moment at selected total values.

## Relative arithmetic and endpoint monodromy at m=2

For ξ=1000,g0=1 the full v range gives b∈[1/1002,1/1000], so the independently exact original common two-contour proof applies unchanged. On the inactive part 0<v<1, B2(v)=v. Since dv=−g0 db/b², the actual signed relative differential after the two original monodromies is proportional to
```
eta = (1/b−1000) R(w,b) db / (b² sqrt(q(w,b))) .
```
It lives on the **cubic** relative curve Y²=q(w,b), different from the two-complete-internal-width quartic b q. The numerator R is the same corrected physical n10 signed coefficient extracted using ν=13/2 and effective A_b. R vanishes at least to order one in b at zero, from the marked pair expansion (every term contains b); hence the finite nonbranch punctures over b=0 have pole order ≤2. The branch points have only second-kind poles, and the cubic infinity is regular for this form (R=O(1), the extra b^-2 factor, and b^(-3/2) from the root). The two residues over b=0 are opposite. They cannot be ignored.

At w=1 the exact relative quotient basis is (db/Y, b db/Y, db/(bY)). The actual eta and first-w derivative in this basis reduce with ranks39 and 42, respectively. In two primes:
```
p 1000003: eta=(399417,31470,959204), D_w eta=(553639,512325,250143).
p 1000033: eta=(425178,399128,945067), D_w eta=(495525,166434,455988).
```
The residue-normalized second-kind derivative D_w eta−(r′/r)eta has elliptic pair (45710,632965) and (707366,759285), respectively. Here r is the actual residue over b=0 and r′/r is computed from the ratio of residual coefficients of the first jet and base at the same anchored √q gauge. Relative j′ is 836578 and 838411. All are exact two-prime certificates with correct ν=13/2 and explicit first-w jets, no finite-difference reconstruction. Thus the derivative of eta/r is second kind and nonexact in a genuinely moving elliptic curve.

At the shared endpoint b=1/1000 take two single secondary loops through the collision of different moving b-root labels with that endpoint. The direct cubic check verifies that both, in fact all three, are smooth degree-three relative fibers, the other endpoint safe and b=0 unramified there. The compact difference of the transported relative chains is again nonzero modulo twice the lattice by the distinct-ramification Abel argument. Tail 1<v<2 has b in [1/1002,1/1001] and the same root bands as the already certified full domain; no tail term varies on these secondary loops. Any extra puncture cycle contributions are integer multiples of r(w) and disappear upon dividing by r and differentiating. The resulting compact-cycle period of D_w(eta/r) is non-Liouvillian, so the actual integrated moving cutoff was not ordinary algebraic-dlog. Relative exact primitive endpoint terms cancel in the difference of the two same-endpoint variations (or give algebraic terms that can be subtracted without changing the argument). This tests the signed full positive conditional integral, not only a change of density near the base.

The result is a genuine new exterior coordinate integrated at fixed source by compensating one held width against it. It does not claim that g varies with c also held fixed, that all original widths are independent on the slice, or that the remaining condition ξ can be integrated without further proof.

## Replay A: exact source, marked covariance and Jacobian

Run the [standalone checker](verify_n10_compensating_return_current.py).

## Replay B: exact primary contours and direct cubic endpoint tests

Run the [standalone checker](verify_n10_compensating_return_cubic_geometry.py).

## Replay C: exact physical relative third-kind arithmetic and normalized derivative

Run both argv primes. Use Python, SymPy, and the repository code/ directory on PYTHONPATH. The independent first two checkers take no arguments. Pass 1000003 and 1000033 to the last checker in separate runs.

Run the [standalone checker](verify_n10_compensating_return_relative_jet.py).
