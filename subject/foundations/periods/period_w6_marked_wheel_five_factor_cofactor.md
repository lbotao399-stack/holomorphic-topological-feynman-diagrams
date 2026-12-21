# Five-factor contraction for the W6 deletion mixed numerator

Scope: actual frozen marked deletion graph G_d=W6−04, physical gauge and omitted column 01, after rim4 suppression to H=W5 and p=t34/(t34+t45). This is a structural factorization of the difficult signed numerator, not a resulting 7D cubature estimate. It replaces repeated ten-row current determinants or generic mixed interpolation by five explicit small forest polynomials.

## Unique matching behind the marked wheel cofactor

Use the H star spanning tree and as cycle basis the five oriented rim triangles, consecutive rim indices (12,23,35,56,61). Lift this basis to G_d by replacing edge 35 with its two oriented legs 34 and 45; an integral cycle basis remains integral with the same U. Each rim edge has its own unit cycle column in this basis, and each spoke is the signed difference of its two adjacent cycle columns. In the stacked two-current cofactor, the two split-leg columns both lie in the same 2D row pair. Contracting them against that pair contributes their two-current wedge. The four remaining rim columns each contract against a different row pair, leaving one row per pair whose spoke entries are the rim–spoke current wedges multiplied by the associated signed cycle coefficients.

Delete the marked spoke column 01. In row order (12,23,56,61) and column order (02,03,05,06), the remaining support pattern is
```
* 0 0 0
* * 0 0
0 0 * *
0 0 0 *
```
Thus the determinant uses a unique perfect matching, and **Q_d is the product of four ordinary wedges on pairs (12,02),(23,03),(56,05),(61,06), times the split-leg wedge**, up to a basis/ordering sign. Apply the determinant-one shear λ⁺→λ⁺−5λ⁻. The sheared plus source at rim4 is zero, so both plus leg currents are the same sheared current on edge 35. The transverse leg currents differ by the unit injection at rim4. Their wedge is therefore exactly ±y_35^+(sheared). The other four pairs use ordinary H currents; their plus source is fixed λ=(1,2,3,3,2), and their transverse source is (1−p)e3+p e5 (ground at 0). Each ordinary wedge is affine in p; the fifth factor is independent of p. This explains the local degree-four bound in p as a direct four-linear-factor product and shows its nonconstant p roots are real, without any hyperlog arithmetic inference.

## Exact single-Kirchhoff normalization of each wedge

Let B_e be the grounded incidence column of oriented edge e in H, n=5 the grounded vertex count, c_e=1/t_e, L=Σ c_e B_e B_eᵀ, and Λ=(λ,(1−p)e3+p e5). Then
wedge(y_e,y_f) = c_e c_f det([B_e,B_f]ᵀ L^(-1) Λ).
To expand its numerator, take the coefficient of h_1 h_2 in det(L+h_1 λ B_eᵀ+h_2((1−p)e3+p e5)B_fᵀ). The determinant lemma shows this equals det(L) times the displayed 2×2 determinant without c_e c_f. Cauchy–Binet writes the coefficient as the sum over |S|=3 of det([B_S,Λ]) det([B_S,B_e,B_f]) ∏_(g∈S)c_g. If an edge e or f occurs in S, the second determinant vanishes. Thus after multiplying by c_e c_f it is still multiaffine in all conductances. Multiplication by ∏ t_e gives a resistance polynomial with monomial ∏_(g∉S∪{e,f}) t_g for that term, over the common denominator U_H=det L∏t_e. The coefficient is affine in p. The analogous response formula for a single sheared edge current takes the h coefficient using |S|=4, and denominator U_H again. These are actual rooted-forest/tree formulas, not products of independently sampled ensemble currents.

Consequently
**F=U_H^5 Q_d = ± W_(12,02) W_(23,03) W_(56,05) W_(61,06) Y_35**, 
where every factor is a homogeneous degree-five squarefree resistance polynomial. W_(e,f) is independent of the resistance of its own two queried edges, and Y_35 is independent of t35. The full mixed numerator square can remain a product of five individually squared factors, rather than expanding the multivariate polynomial.

## Exact workload and checking

In physical retained H edge order (01,02,03,05,06,12,23,35,56,61), direct exact signed incidence-determinant enumeration finds **10,21,21,10,66** nonzero support terms in these five factors, respectively; for the first four this counts a term if either endpoint p coefficient is nonzero. Total 128 terms, with largest absolute endpoint coefficient respectively (6,8,8,6,8). Generating all candidates uses only four × binom(8,3) and one × binom(9,4) small incidence operations. The formulas include g=01 with t01=1. Independent exact replay against the original ten-row grounded current solver at three non-grid rational (a,b,p) triples reproduced the same F (ratios all +1 with the chosen orientations).

For region/Duffy evaluation substitute positive compact resistance coordinates into these five small factors, carrying the known compact binomial factors without expanding F². The factorization does not claim that these factors depend on disjoint outside variables: their supports overlap, so the 7D integration still requires actual contractions or certified cubature. It specifically removes the prior generic mixed numerator interpolation/evaluation bottleneck, not the full integration bottleneck. No new value, bound on the full period, or special-value claim.

Exact support enumeration (standalone set text=console.log):
```javascript
const E=[[0,1],[0,2],[0,3],[0,5],[0,6],[1,2],[2,3],[3,5],[5,6],[6,1]],V=[1,2,3,5,6],inc=E.map(([a,b])=>V.map(j=>(j===a?1:0)-(j===b?1:0))),P=[1,2,3,3,2],M0=[0,0,1,0,0],M1=[0,0,0,1,0];
function det(C){let z=0;function r(i,m,p,s){if(i===C.length){z+=p*s;return;}for(let j=0;j<C.length;j++)if(!(m>>j&1)&&C[i][j]){let n=0;for(let k=j+1;k<C.length;k++)n+=m>>k&1;r(i+1,m|(1<<j),p*C[i][j],n%2?-s:s);}}r(0,0,1,1);return z;}
const comb=(a,k)=>!k?[[]]:a.flatMap((x,i)=>comb(a.slice(i+1),k-1).map(y=>[x,...y]));
let idx=E.map((_,i)=>i);
function br(e,f){return comb(idx.filter(i=>i!==e&&i!==f),3).map(I=>{let W=I.map(i=>inc[i]),u=det([...W,inc[e],inc[f]]);return [I,[u*det([...W,P,M0]),u*det([...W,P,M1])]];}).filter(([,p])=>p.some(x=>x));}
function flow(e){return comb(idx.filter(i=>i!==e),4).map(I=>{let W=I.map(i=>inc[i]);return[I,det([...W,inc[e]])*det([...W,P])];}).filter(([,x])=>x);}
let B=[[5,1],[6,2],[8,3],[9,4]].map(ef=>br(...ef)),R=flow(7);text({length:B.map(z=>z.length),R:R.length, maxB:B.map(z=>Math.max(...z.flatMap(([,v])=>v.map(Math.abs)))),maxFlow:Math.max(...R.map(([,x])=>Math.abs(x)))});

```
