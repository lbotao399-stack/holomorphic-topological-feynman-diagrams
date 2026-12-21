# Full W6 unramified direct order, MZV classification, and exact first endpoint

Scope: the complete fixed positive W6 projector coefficient, with the full signed bordered current numerator and rational frozen sources. This gives an exact classification in the algebra of ordinary multiple zeta values and a concrete nondegenerate first integration endpoint; it does not identify a particular zeta combination, purity, motivic indecomposable, or numerical value. It gives a direct complete ordered route **before** the virtual-spoke deletion, not a claim the previous reduced 7D order can be arbitrarily extended.

## Restore one beta-integrated resistance and reduce the full period in a different order

Use the proven unsplit bordered representation ([rational series form](period_w6_positive_projector_reduced_rational_series.md) and [rank-one deletion](period_w6_positive_projector_rank_one_deletion.md)):
M=(1/11)∫_(W6,t01=1) r R(t)²/U(t)² d¹¹t, with r=t04.
R is the actual signed 12×12 determinant with eleven columns (C_e y_e^+,C_e y_e^-) and one constant border (0,C_04). By the exact tree-current formula each y is rational with polynomial numerator over U. Hence R=Rtilde/U¹¹ and M is an absolutely convergent rational-polynomial-numerator period r Rtilde²/(11 U²⁴) on the affine gauge t01=1. The numerator is retained; neither its determinant signs nor the short-circuit/degree-two information are replaced by a bare wheel. Absolute convergence was proved/read back from the original positive representation and its cube atlas, not assumed termwise for any arbitrary numerator expansion.

The explicit wheel order
```
02, 12, 23, 03, 34, 04, 45, 05, 56, 06, 61, 01
```
has active-boundary populations after each nontrivial prefix
```
2, 3, 3, 3, 3, 3, 3, 3, 3, 3, 2
```
by the definition (a vertex is incident to a prefix edge and to a remaining edge). In particular the gauge edge 01 is **last**. Brown, [On the periods of some Feynman integrals](https://arxiv.org/abs/0910.0114), Theorem 118 gives matrix type and positivity at vertex-width ≤3; Lemma 117 gives an unramified linear reduction for the graph polynomial; Definition 36 and Example 120 explicitly allow arbitrary rational-coefficient polynomial numerators and powers of the graph polynomial in a convergent affine gauge, and Theorem 121/Corollary 122 give ordinary MZVs. This is the combination relevant here, not the theorem exclusively about the bare residue with denominator exponent two. The prior reduced-coordinate quadratic is not an obstruction to this different complete order; its roots arose from performing the virtual-spoke beta contraction first and using different coordinates.

## The first variable has rational, weight-zero endpoint for the full numerator

Let x=t02 and keep all other non-gauge variables positive. Then U=A+Bx, A,B>0. Write θ=Bx/(A+Bx); dx/U²=dθ/(AB). Varying x is a rank-one update of the cycle Kirchhoff matrix. For fixed other resistances discharging sources λ, both currents interpolate affinely in θ. The designated column x has an exact factor (1−θ), since the x-current vanishes on deleting that edge. After factoring it, all remaining column variations lie in a subspace of dimension at most six: the two source variations share one fixed spinor ratio, times a six-dimensional cycle column. If that fixed spinor is zero the determinant is identically zero; otherwise the fixed x column lies in the same variation subspace, so the variation modulo it has dimension at most five. The constant border introduces no θ degree. Therefore R=(1−θ)P₅(θ), deg P₅≤5, with rational functions of the outside resistances as coefficients. Gauge t01=1 is already fixed; it introduces no integration variable or logarithm.

Consequently the first integrated endpoint is the empty word, with exact rational coefficient
r/(11AB) Σ_(i,j=0)^5 p_i p_j · 2/[(i+j+1)(i+j+2)(i+j+3)],
where p_i=[θ^i]P₅. This proves weight zero, not merely the absence of a visible logarithm at one fixture. Brown's integration filtration increases by at most one per subsequent variable (Theorem 121 proof), leaving a weight bound **≤10** for this MZV representation. This argument uses the inhomogeneous affine slice directly as allowed in Example 120. It does not apply the more specific weight N−3 bound for the bare primitive residue or assert purity. More generally, a convergent rational function in the first edge with only one distinct affine pole has zero log coefficient by decay at infinity, consistent with the determinant proof.

## Nondegenerate exact physical fixture

Set all other resistances to one except t06=2 (and r=t04=1, mark=1). Compute unsplit currents and the full signed R with the constant border as above. Then A=225, B=271 and the coefficients p_i in order 0,...,5 are
```
0
-191224852/5787861328125
21843439618/1568510419921875
5080528529986/141688774599609375
1601066066305888/115192973749482421875
48599383016981888/31217295886109736328125
```
Exact interpolation used six interior rational θ nodes; two independent off-grid exact current-cofactor checks passed. The full first integrated endpoint value at this nondegenerate fixture, including r/11, is
**341271242836280865315715797521197784 / 21569942906100225821592351448722578365802764892578125.**
It includes the exact cancellation structure; no constant has been inferred from numerical fitting. The remaining ten symbolic integrations are covered by the reducibility criterion by the direct W6 graph order but were not executed to identify an MZV expression.

Standalone full first-endpoint checker (set text=console.log):
```javascript

const gg=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a};
const F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b;}let g=gg(a,b);return [a/g,b/g]};
const Z=F(0),O=F(1),B=(x,y)=>x[0]*y[1]<y[0]*x[1],add=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),sub=(x,y)=>F(x[0]*y[1]-y[0]*x[1],x[1]*y[1]),mul=(x,y)=>F(x[0]*y[0],x[1]*y[1]),div=(x,y)=>F(x[0]*y[1],x[1]*y[0]),pow=(x,n)=>F(x[0]**BigInt(n),x[1]**BigInt(n));

const E=[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[1,2],[2,3],[3,4],[4,5],[5,6],[6,1]];
const C=Array.from({length:6},(_,i)=>E.map((_,j)=>j===6+i||j===i?1:j===(i+1)%6?-1:0)); // spokes rows from hub around rim and back
const sp=[-16,1,2,3,5,3,2],sm=[-1,0,0,0,1,0,0];
const t=E.map((_,j)=>F(j===5?2:1)); // t06=2, others fixed 1 except x=t02
function det(M){let d=O;for(let i=0;i<M.length;i++){let j=i;while(j<M.length&&!M[j][i][0])j++;if(j===M.length)return Z;if(j!==i){[M[j],M[i]]=[M[i],M[j]];d=mul(d,F(-1));}let q=M[i][i];d=mul(d,q);for(let j=i+1;j<M.length;j++)if(M[j][i][0]){let q1=div(M[j][i],q);for(let k=i+1;k<M.length;k++)M[j][k]=sub(M[j][k],mul(q1,M[i][k]));}}return d;}
function U(x){t[1]=x;return det(C.map(a=>C.map(b=>t.reduce((s,r,k)=>add(s,mul(r,F(a[k]*b[k]))),Z))));}
let AA=U(Z),BB=sub(U(O),AA);
function R(x){t[1]=x;let G=Array.from({length:6},()=>Array(8).fill(Z));
for(let j=0;j<E.length;j++){let [a,b]=E[j],d=div(O,t[j]);for(let[u,l]of [[a,1],[b,-1]])if(u)for(let[v,k]of [[a,1],[b,-1]])if(v)G[u-1][v-1]=add(G[u-1][v-1],mul(d,F(l*k)));}
for(let i=0;i<6;i++){G[i][6]=F(sp[i+1]);G[i][7]=F(sm[i+1]);}
for(let i=0;i<6;i++){let q=G[i][i];for(let k=i;k<8;k++)G[i][k]=div(G[i][k],q);for(let j=0;j<6;j++)if(j!==i){let a=G[j][i];for(let k=i;k<8;k++)G[j][k]=sub(G[j][k],mul(a,G[i][k]));}}
let P=[[Z,Z],...G.map(a=>a.slice(6))], Y=E.map(([i,j],k)=>[0,1].map(s=>div(sub(P[i][s],P[j][s]),t[k])));
return det([0,1].flatMap(s=>C.map(r=>[...r.slice(1).map((c,j)=>mul(F(c),Y[j+1][s])),s?F(r[3]):Z])));
}
function val(th){let x=div(mul(AA,th),mul(BB,sub(O,th)));return div(R(x),sub(O,th));}
const nodes=Array.from({length:6},(_,j)=>F(j+1,7));
let P=Array(6).fill(Z);
for(let j=0;j<6;j++){let L=[O],d=O;for(let k=0;k<6;k++)if(k!==j){
 let W=Array(L.length+1).fill(Z);for(let i=0;i<L.length;i++){W[i]=sub(W[i],mul(L[i],nodes[k]));W[i+1]=add(W[i+1],L[i]);}L=W;d=mul(d,sub(nodes[j],nodes[k]));}
 let h=div(val(nodes[j]),d);for(let i=0;i<6;i++)P[i]=add(P[i],mul(h,L[i]));}
let checks=[F(1,2),F(2,3)].map(x=>P.reduce((s,v,j)=>add(s,mul(v,pow(x,j))),Z).join('/')===val(x).join('/'));
let J=Z;for(let i=0;i<6;i++)for(let j=0;j<6;j++)J=add(J,mul(mul(P[i],P[j]),F(2,(i+j+1)*(i+j+2)*(i+j+3))));
let I=div(J,mul(F(11),mul(AA,BB)));text({A:AA.join('/'),B:BB.join('/'),P:P.map(z=>z.join('/')),checks,J:J.join('/'),endpoint:I.join('/')});
```
