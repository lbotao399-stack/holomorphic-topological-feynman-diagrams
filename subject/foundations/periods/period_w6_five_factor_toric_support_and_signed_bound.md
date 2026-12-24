# Toric compression and signed chart bounds for the five-factor W6 numerator

Scope: the gauge-01 W6 deletion coefficient, with degree-two rim4 suppressed to H=W5. This uses the actual five forest-polynomial factors from period_w6_marked_wheel_five_factor_cofactor.md, not a scalar period surrogate. It certifies a global integrable envelope after support extraction and a finite signed-moment bound per chart. The charts have not been summed numerically.

## Mark gauge and exact factor valuations on H cubes

Use a minimum-spanning-tree chart of H, with largest chord j fixing t_j=1. H has 10 edges, 5 loops, 121 trees and 5!=120 chord orders. Let μ be its selected cotree monomial and U~=U_H/μ. The physical coefficient after suppression is r Q_m²s²/(1716 U_H²) in the old gauge t_m=1, m=01, with dp. In the new gauge, the Jacobian scales with t_m^(-10), U_H^-2 supplies t_m^10, and r supplies t_m^-1. Thus the chart integrand is
(J/μ²)(r/t_m) · (Π_i W_i~²) · s²/(1716 U~^12),
where W_i~=W_i/μ for all five forest factors (the last is Y_35) and Q_m²=Π_i W_i~²/U~^10. Every retained factor monomial really is a cotree: the incidence determinant on the tree edges plus queried edges must be nonzero. All normalized factor exponents are therefore nonnegative on every chart by minimum-tree cotree dominance.

For each of the 9 monomial chart coordinates take m_ik=min of its exponent among actual nonzero support terms of W_i~, and write W_i~=x^m_i A_i with A_i polynomial. Then the exact density is
**x^α · (Π_i A_i²) · s²/(1716 U~^12)**,
where α=exp(J/μ²)+exp(r)−exp(t_m)+2Σ_i m_i. Each component of α is nonnegative. Here is a proof not relying on a search. The J/μ² exponents are nonnegative by proper wheel sparsity. Each exponent of t_m or r is 0 or 1, so the only dangerous case is base exponent −1 in a coordinate dividing t_m. At fixed other chart variables and generic p∈(0,1), the original deletion cofactor identity gives Q_m=(t_m/t_{j'})Q_{j'}, with j'=j for an unsplit gauge edge, or j'=34 with t_{34}=p when the reunited rim r is the gauge. Every Q_{j'} is bounded by the fixed current maxima. Hence Q_m=O(x_k) at that face, and the normalized numerator U~^5 Q_m also vanishes identically there. This forces positive valuation in at least one forest factor: same-degree cotree monomials have distinct normalized chart monomials by invertibility of the logarithmic chart plus overall scale, so setting a coordinate to zero with valuation zero leaves a nonzero polynomial, and the polynomial ring has no zero divisors. The squared factors therefore repair the Laurent exponent.

There are four global forced resistance factors visible in support: W_(12,02) and W_(61,06) each contain t01; W_(23,03) contains t02; W_(56,05) contains t06. In particular every chart where mark01 is a tree edge has exact exponent 3 in its tree-fraction coordinate after including the apparent inverse mark. These four factors refer to actual signed nonzero support, not separate triangle approximations.

Exact enumeration of all 14520 charts confirms no negative residual exponents, although 8928 charts have at least one negative exponent **before** forest-factor common monomial extraction. Mark01 is a tree edge in 6600 charts and all 6600 have exponent 3 as predicted. Across charts the four consecutive ratio exponent minima (respectively maxima) are (0,1,1,1) and (11,11,9,2). Reflection pairs charts freely: it fixes only spokes01 and reunited rim35 as edges, fewer than five required to fix an ordered cotree, giving exactly 7260 scalar pairs.

## Realistic finite signed-moment upper bound

The factorized numerator permits a per-chart upper bound retaining cancellations, with only small supports. Let dμ_α=x^α dx dp on the 10D unit cube; 1≤U~ and |s|≤16 supply the uniform prefactor 256/1716. For each residual factor A_i=Σ_M x^{e_M}((1−p)a_M+pb_M), put L_i=Σ_M max(|a_M|,|b_M|), with a=b for the p-independent factor. For any single retained factor j, or retained pair I={i,j}, form B_I=∏_(i∈I) A_i using exact signed sparse multiplication. Then the full chart contribution is bounded above by
**(256/1716) [Π_(i∉I)L_i²] ∫ B_I² dμ_α.**
Each signed square moment is exact via pairwise monomial contractions:
Σ_(M,N) [∫_0^1 c_M(p)c_N(p)dp] / Π_k(α_k+e_Mk+e_Nk+1).
For one retained factor the bracket is (2a_Ma_N+a_Mb_N+b_Ma_N+2b_Mb_N)/6. For a retained pair use ordinary power moments through degree four (or beta moments), again rational. All the signs within each retained square and within the chosen paired-polynomial product are kept. Take the minimum of the five single choices and, optionally, the pair of the two 10-term factors (at most 100 terms before merging). Moment denominators in the nine cube directions are bounded by 32: tree residual powers are ≤1 per factor, ratio powers ≤5−k per factor, and combine with the measured α maxima. The p powers are at most four. Hence a common exact integer scale LCM(1,…,32)^10 suffices for every monomial moment, making the accumulation pure integer if desired. Counts before symmetry are 5438 monomial-pair terms per chart for all five singles, at most 15438 with the small pair decision; reflection cuts the total to at most 112079880 simple terms, none requiring a graph solve or global tensor expansion. No claim that this signed selective upper will be close to the period without replay.

For contrast, exact positive Jacobi tensor integration of the **entire** residual numerator at every chart, with p integrated as its degree-eight polynomial, still requires 2,352,000 to 25,312,500 outer tensor nodes per chart by coordinate degree, or 116,984,868,250 before reflection for all charts. The selective signed bound specifically avoids that count; these counts are for the straightforward tensor degree rule, not lower bounds on every possible integration method. No whole-period numerical result or special value.

Exact chart-support scan (standalone JS set text=console.log):
```javascript
const E=[[0,1],[0,2],[0,3],[0,5],[0,6],[1,2],[2,3],[3,5],[5,6],[6,1]],V=[1,2,3,5,6],inc=E.map(([a,b])=>V.map(j=>(j===a?1:0)-(j===b?1:0))),P=[1,2,3,3,2],M0=[0,0,1,0,0],M1=[0,0,0,1,0];
function det(C){let z=0;function r(i,m,p,s){if(i===C.length){z+=p*s;return;}for(let j=0;j<C.length;j++)if(!(m>>j&1)&&C[i][j]){let n=0;for(let k=j+1;k<C.length;k++)n+=m>>k&1;r(i+1,m|(1<<j),p*C[i][j],n%2?-s:s);}}r(0,0,1,1);return z;}
const comb=(a,k)=>!k?[[]]:a.flatMap((x,i)=>comb(a.slice(i+1),k-1).map(y=>[x,...y]));
let idx=E.map((_,i)=>i);
function br(e,f){return comb(idx.filter(i=>i!==e&&i!==f),3).map(I=>{let W=I.map(i=>inc[i]),u=det([...W,inc[e],inc[f]]);return [I,[u*det([...W,P,M0]),u*det([...W,P,M1])]];}).filter(([,p])=>p.some(x=>x));}
function flow(e){return comb(idx.filter(i=>i!==e),4).map(I=>{let W=I.map(i=>inc[i]);return[I,det([...W,inc[e]])*det([...W,P])];}).filter(([,x])=>x);}
let B=[[5,1],[6,2],[8,3],[9,4]].map(ef=>br(...ef)),R=flow(7);
const ect=[[5,1],[6,2],[8,3],[9,4],[7]], m=0,r=7;
const mask=S=>S.reduce((a,j)=>a|(1<<j),0),full=(1<<10)-1;
let supports=[...B,R].map((z,k)=>z.map(([I,v])=>[full^mask([...I,...ect[k]]),v]));
let trees=comb(idx,5).filter(I=>det(I.map(i=>inc[i]))!==0);
function perm(ch,fn,p=[]){if(!ch.length){fn(p);return;}for(let j of ch)perm(ch.filter(k=>k!==j),fn,[...p,j]);}
let count=0,negative=0,maxmin=Array(9).fill(0),minmin=Array(9).fill(999),cntSupp=0,maxCube=0, minCube=Infinity,sumCube=0,byGauge={},minGain=Infinity,markTreeHist={},pc=0;
for(let tree of trees){let ch=idx.filter(i=>!tree.includes(i));
function path(x,g,back){if(x===g)return [];for(let j of tree){let[a,b]=E[j];if(a!==x&&b!==x)continue;let y=x===a?b:a;if(y===back)continue;let p=path(y,g,x);if(p)return[j,...p];}return null;}
let paths=Object.fromEntries(ch.map(j=>[j,path(...E[j],-1)]));
perm(ch, L=>{
 let ex=idx.map((i)=>Array.from({length:9},(_,k)=>k<5?Number(i===tree[k]):Number(L.slice(0,k-4).includes(i)||L.slice(0,k-4).some(c=>paths[c].includes(i))))) ;
 let mu=Array.from({length:9},(_,k)=>ch.reduce((a,i)=>a+ex[i][k],0));
 let j=Array.from({length:9},(_,k)=>ex.reduce((a,x)=>a+x[k],0)-1-2*mu[k]);
 let base=Array.from({length:9},(_,k)=>j[k]+ex[r][k]-ex[m][k]);
 let raw=supports.map(P=>P.map(([b,z])=>Array.from({length:9},(_,k)=>idx.reduce((a,i)=>a+((b>>i&1)?ex[i][k]:0),-mu[k]))));
 let min=raw.map(R=>Array.from({length:9},(_,k)=>Math.min(...R.map(X=>X[k]))));
 let max=raw.map(R=>Array.from({length:9},(_,k)=>Math.max(...R.map(X=>X[k]))));
 if(min.flat().some(x=>x<0))throw Error('not cotree');
 let decay=min[0].map((_,k)=>2*min.reduce((a,z)=>a+z[k],0)),alpha=base.map((z,k)=>z+decay[k]);
 if(alpha.some(x=>x<0))negative++;
 if(base.some(x=>x<0))pc++;
 let pnt=max[0].map((_,k)=>1+max.reduce((a,z,i)=>a+z[k]-min[i][k],0)).reduce((a,x)=>a*x,1);
 sumCube+=pnt;maxCube=Math.max(maxCube,pnt);minCube=Math.min(minCube,pnt);
 for(let k=0;k<9;k++){maxmin[k]=Math.max(maxmin[k],alpha[k]);minmin[k]=Math.min(minmin[k],alpha[k]);}
 if(tree.includes(m)){let k=tree.indexOf(m);markTreeHist[alpha[k]]=(markTreeHist[alpha[k]]??0)+1;}
 let gauge=L[4], b=byGauge[gauge]??{n:0,max:0,min:Infinity,mass:0};b.n++;b.min=Math.min(b.min,pnt);b.max=Math.max(b.max,pnt);b.mass+=pnt;byGauge[gauge]=b;count++;
});}
console.log({trees:trees.length,count,negative,potentialBefore:pc,maxmin,minmin,markTreeHist,minCube,maxCube,sumCube,byGauge});
```
