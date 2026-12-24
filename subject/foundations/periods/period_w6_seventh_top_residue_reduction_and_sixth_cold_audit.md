# W6 sixth top-weight cold audit and restricted seventh-edge reduction

Scope: audited actual signed sixth top piece and moved only the seventh physical resistance w=t45, keeping gauge t01=1 and remaining outside t05,t56,t61=1, t06=2. No seventh nonzero symbol or exact numerical value is asserted.

## Independent cold check of G1/G2 separation

Use the exact two V-pole residue families and W primitive in period_w6_four_edge_exact_endpoint_and_nonzero_weight2_symbol.md. At generic T,G,t the R_A part is the only rational part contributing to the W=−ht residue (G1), and R_B is the only one at W=−J (G2); derivative log terms likewise split by their poles. A rational part analytic at the selected pole over the rational parameter field has identically zero contribution even when some unchosen special parameters collide. In R_A the potential denominators at W=−ht are powers of W, −h²t² (from KW+htJ) and T; in R_B at W=−J they involve powers of J and T, not W+ht. The primitive V1 terms contributing to G1 or G2 are just evaluations of V1 at those poles and inherit powers of W,T there. No hidden LCD from an arbitrary normalized partial fraction is needed. Taking the t-residue at T=L=0 then produces, respectively, only b=0 and g=0 as u-pole loci: t at T=0 is −b/d, J at T=0 is hg/d. For G1 at outer b=0 use t=(T−B)/d, B=g+h; for G2 at outer g=0 use J=(hg+jT)/d. Hence the rational outside coefficients have no j, g0 or b0 denominators. Derivatives in the two local fields only increase powers of existing divisors.

At fixed positive outside w, scale T,G,W,V by v and keep x fixed. The exact Jacobian in the five physical integrated variables is unaffected in valuation. For G1 the normalized evaluation denominator is −(h/v)^2t² and for G2 J/v has nonzero G/v coefficient h/d. The normalized pole variables are formal local coordinates; their nonzero scalar coefficient limits at v∞ justify taking the same residues after scaling. Thus both prefactors have O(v^-3) decay from v F²/U^14 with F=O(v^5), just like G3, and their two finite simple residues are opposite.

Tangent/branch audit: Φ₁→0 at ξ∞. In Φ₂ the ±ζ₂ and ±Li₂(1/(1+η)) cancel at ξ∞, and the logarithmic product tends to zero. K₂ actually converges absolutely and tends to zero as η∞. To check a controlled bound set y=ξ/(ξ+η), D=(1+η)ξ+η. The first and third Li₂ terms combine as Li₂(y)−Li₂(y ξ/(ξ+1)), bounded by log(1+ξ/η)/(ξ+1) via monotone derivative of Li₂. The remaining Li₂ terms are individually O(1/[η(ξ+1)]) after pairing Li₂(1/(1+η)) with −Li₂(ξ/D). The log product is bounded by 2/(1+η) log(1+η/ξ) for η≥3, since its ratios are 1+η²/D and 1−ξ/D. Integrating against dlog ξ gives O((1+log²η)/η). K₁ and the paired KΔ also decay. Hence there is no η-dependent tangent from ξ→∞ in any actual combined kernel, and the outer H integrals likewise converge on their physical path. Finite-part conventions from separate divergent G3 series may be eliminated by the exact opposite-residue pairing before either endpoint.

At η=−κ/(1+κ) the only ξ-puncture meeting the lower endpoint is D=0; all other log divisors stay nonzero locally. Explicit dilog inversion at D=0 and the included log product reproduce the G2 first-cut quotient log[−ηξ/(D(ξ+1))] modulo sign torsion, as derived in the complete projected sixth note. Altering the local continuation by winding shifts such internal integrals by constant-period products, killed by the iterated prime-wedge projection. This audit found no additional competitor to the sixth projected top symbol.

## Seventh affine reduction

Let v=t04,u=t34,w=t45. The exact tree coefficients give
```
h=2v,  g0=(6+12w)v,  b0=(8+12w)v,
d=8+12w+12v,  j=5+8w+6v,
g=g0+du, b=g+h, c=h+j, a=(gc+hj)/d.
```
Use κ=3+6w, ξ=g/h, η=j/h. Then ξ travels κ→∞ and η travels ∞→3, and
  v=(5+8w)/(2(η−3)),
  d=2[(1+κ)η+κ]/(η−3).
The actual sixth top still has just −Σ_i R_i(w) H_i(κ), with i=G1,G2,G3 paired and H_i=∫_(∞)^3 K_i(η;κ)dlog(η+κ/(1+κ)). Same positive endpoint convergence holds for all w>0.

Each R_i(w) lies in Q[w,1/(8+12w)]: the t,u extractions above and the graph forest coefficients are localized only at h=2v and d; when taking the remaining v-residue at zero, the only new Taylor unit is d|_(v=0)=8+12w. This argument does not require proving a degree bound on the Laurent polynomial. Therefore, as a rational differential in w, each R_i(w)dw is a constant multiple of dlog(8+12w)=dlog(κ+1) plus an exact rational differential. Integrating that exact part by parts lowers weight, since dH_i lowers by one and the endpoint products preserve their at-most-sixth weight. Thus the actual seventh top part is contained in the span of three unit integrals
  ∫_(κ=3)^∞ H_i(κ) dlog(κ+1),
each weighted by just one unknown rational residue at w=−2/3. No coefficient of this seventh span is evaluated or asserted nonzero.

For completeness the sufficient seventh alphabet for this TOP piece is
  {0, −1, 1, −1/2, 1/2, −3, −1/3, −3/4, 3, ∞}.
On the ξ line the letters and endpoints are {0,−1,−η,−η/(1+η),−1/2,1,κ,∞}; applying the moving-letter differential first in η, including the movement of κ, produces the η family {0,−1,1,±1/2,−κ,−κ/(1+κ),3,∞}. At η=∞ endpoint/tangent constants from the ξ logarithm factorizations depend only on κ and 1+κ (or lower constants), already included. This can also be seen with q=κ/ξ, endpoints q=0,1; normalized log constants are monomials in κ, η and 1+η, and the regularized ξ upper asymptotic of the paired Φ₃ yields the same factors. On the η line only −κ and −κ/(1+κ) move. Their mutual difference is −κ²/(1+κ), and collisions with a fixed finite c occur at κ=−c or κ=−c/(1+c), retaining only finite values and including −1 as moving-letter pole. The listed alphabet is their union with the κ=3,∞ endpoints and the rational prefactor pole −1; no interior positive singularity on κ>3. This is an upper alphabet for the maximal-weight kernels, not a claim about all lower-weight terms or all general outside profiles.

Exact Kirchhoff coefficient checker (set text=console.log; first table is w^0, second w^1):
```javascript

const E=[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[1,2],[2,3],[3,4],[4,5],[5,6],[6,1]],v=[1,2,3,4,5,6],N=E.map(([a,b])=>v.map(x=>Number(a===x)-Number(b===x))),edges=E.map((_,i)=>i);
function trees(){let C=[];for(let m=0;m<4096;m++){let d=Array.from({length:7},(_,j)=>j),cnt=0,root=j=>d[j]===j?j:root(d[j]);for(let j=0;j<12;j++)if(m>>j&1){let [a,b]=E[j],p=root(a),q=root(b);if(p!==q)d[q]=p,cnt++;else {cnt=-10;break;}}if(cnt===6)C.push(m);}return C;}
const vars=[1,6,7,2,8,3,9];let U=Array(128).fill(0);
for(let m of trees()){let k=vars.reduce((s,e,i)=>s+(!(m>>e&1)?2**i:0),0);U[k]+=m>>5&1?1:2;}
for (const z of [0,64]) {const h=i=>Array.from({length:2},(_,j)=>Array.from({length:2},(_,k)=>U[z+i+16*j+32*k]));let a=h(8),b=h(10),c=h(12),d=h(14),f=h(9),g=f.map((r,i)=>r.map((x,j)=>(x+b[i][j]-c[i][j])/2));
text({a,b,c,d,f,g,h:b.map((a,i)=>a.map((x,j)=>x-g[i][j])),j:f.map((a,i)=>a.map((x,j)=>x-g[i][j]))});
}
```
