# Bare marked-network parity audit and a genuinely mark-preserving exact cancellation

## Locate the convention and prove the orientation rule
Repository source: papers/I_circuits/sections/networks.tex, branch research/ht-kernel-frontiers-20261220. The precise equations are (networks:area-definition) at line 72, (networks:current-area) at line 82, (networks:density-cofactor) at line 93, and (networks:moment) at line 105 of the fetched version. The source explicitly states immediately afterward / nearby that edge reversal leaves this bare two-dimensional kernel unchanged and negates that edge's inserted current, and edge permutation multiplies the ordered kernel by its parity. The form is U_Γ^(−2) times the grouped wedge of two spinor sets of cycle forms, equivalently the cotree-current area. These expressions contain ordered edges, original sources, and a cycle basis, but **no distinguished physical mark factor**. The gauge edge appears only when expressing the same radial-projective form in coordinates. The marked resistor determines a permitted graph/elimination presentation; it is not an extra factor in this named bare period.

More explicitly, under a graph automorphism ρ let t→ρt and sources λ→ρλ, keeping the chosen positive projective orientation induced by the fixed edge order. Original currents map with their directed-edge reversal signs. Transport a cycle basis along the signed edge permutation; changes to the fixed cycle basis are unimodular, and their determinant is squared over the two spinor factors. Therefore the pullback of Ω_(ρλ) is Ω_λ as an intrinsic projective differential form, with no additional mark or orientation sign from the cycles. The projective map itself has degree η=sgn(edge permutation), because on the positive resistance cone the ordered coordinate volume transforms by η and the radial vector is preserved, so its radial contraction transforms by η. Consequently the oriented integrals satisfy K(ρλ)=η K(λ). In particular the rim-split reflection moving mark01 to04 used in the previous note is valid for the bare convention even though it is not a fixed-mark automorphism. This deliberately does not extend to any other physical marking rule if that rule supplies a separate mark-dependent insertion, a propagator normalization, or a fixed source restriction not transported by the symmetry.

For a polynomial current insertion P, transport its edge labels and multiply by reversal signs on individual currents, leaving its spinor slots explicit. If P is an eigenpolynomial of this induced involution with σ=±1, and λ(s)=E+sO with ρE=E,ρO=−O, then the same oriented change of variables gives K_P(s)=ησ K_P(−s). Thus the polynomial in s retains only powers of parity ησ. Arbitrary inserted polynomials decompose by (P±ρP)/2; invariant source components or formal ε parameters may be carried along. This is the full even/odd decomposition in the repository's network convention. It allows odd as well as even current sectors and distinguishes the edge-order sign from the covariance action on the currents.

## A different W6 product forest whose odd symmetry really stabilizes the mark
Subdivide spoke 04 by x=7 (not rim23), marking 01. The explicit edge order and directions are (01,02,03,0x,x4,05,06,12,23,34,45,56,61). Deleting marked vertices 0,1 leaves the rim path 2−3−4−5−6 plus the leaf x attached to 4, one interaction tree with six vertices and seven spokes. It is a legal product forest with 13 edges and six loops.

Reflection of the rim fixing 1 and 4 exchanges 2↔6 and 3↔5, fixes hub/x, and **preserves mark01 and both split legs individually**. It gives two spoke swaps and three rim swaps (12↔61,23↔56,34↔45), hence edge permutation parity −1. Choose invariant frozen sources in vertex order 0,...,7:
λ⁺=(−16,1,2,3,5,3,2,0),   λ⁻=ε(−1,0,0,0,0,0,0,1).
Both are balanced and unchanged by the reflection. Therefore the bare graph integral is exactly zero for all ε. In particular the sixth source jet vanishes globally by a truly mark-preserving odd reflection, rather than by a distinction between marked and gauge edge. For a marked, orientation-covariant insertion eigenpolynomial the general parity rule above applies within the network convention.

This cancellation is nontrivial after split contraction. Orient 0→x→4 and set p=t0x/(t0x+tx4). The reduced transverse sources are pε(δ₄−δ₀), since x carried +ε and hub initially carried −ε. Plus sources are independent of p. Therefore each transverse cotree current is εp times the corresponding W6 unit-response current. The top area wedge picks one dp and five reduced transverse derivatives, so its p dependence is exactly p⁵ε⁶ (times a base form independent of p); signed p contraction multiplies by 1/6 and cannot by itself annihilate a nonzero base coefficient.

At t=(1,2,...,13) in the listed frozen edge order, the grounded Kirchhoff solve is invertible modulo 65537 and the raw stacked cofactor det(C_:e y_e^±) with gauge edge 01 omitted is 26387 mod 65537 at ε=1, hence nonzero rationally. This proves the split-contracted base form is locally nonzero as well. The exact rational split replay below fixes r=t0x+tx4=9 and the remaining listed resistances, confirms the degree-five monomial, and finds det M=31252448 and the integrated signed density
−1569076160212407287753848966507914375/14219762929453332095870881063458702433533551721485701218304
at that base point (positive coordinate orientation p,r; sign only depends on the explicitly frozen convention). The marked reflection gives the opposite density at the reflected projective base point and exact global zero. This is not a statement about the earlier natural pullback packet or generic source values, nor a W6 scalar norm realization.

Exact rational replay for the mark-preserving example; replace text by console.log standalone:
```javascript

const e=[[0,1],[0,2],[0,3],[0,7],[7,4],[0,5],[0,6],[1,2],[2,3],[3,4],[4,5],[5,6],[6,1]];
const tree=[0,1,2,3,4,5,6],ct=e.map((_,i)=>i).filter(i=>!tree.includes(i));
const sp=[-16,1,2,3,5,3,2,0],sm=[-1,0,0,0,0,0,0,1];
const gg=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;};
const F=(a,b=1)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b;}let g=gg(a,b);return [a/g,b/g];};
const mul=(x,y)=>F(x[0]*y[0],x[1]*y[1]), add=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]), sub=(x,y)=>F(x[0]*y[1]-y[0]*x[1],x[1]*y[1]), div=(x,y)=>F(x[0]*y[1],x[1]*y[0]), Z=F(0), O=F(1);
function cyc(i){let [u,v]=e[i],out=Array(e.length).fill(0);out[i]=1;function dfs(x,target,old){if(x===target)return [];for(let j of tree){let [a,b]=e[j];if(x!==a&&x!==b)continue;let z=x===a?b:a;if(z===old)continue;let p=dfs(z,target,x);if(p)return [[j,x===a?1:-1],...p];}return null;}for(let [j,s] of dfs(v,u,-1))out[j]=s;return out;}
const C=ct.map(cyc);
function determinant(t){const A=Array.from({length:7},()=>Array(9).fill(Z));
for(let i=0;i<e.length;i++){let [u,v]=e[i];for(let [x,s] of [[u,1],[v,-1]])if(x)for(let [z,r] of [[u,1],[v,-1]])if(z)A[x-1][z-1]=add(A[x-1][z-1],F(s*r,t[i]));}
for(let i=0;i<7;i++){A[i][7]=F(sp[i+1]);A[i][8]=F(sm[i+1]);}
for(let i=0;i<7;i++){let j=i;while(j<7&&!A[j][i][0])j++;if(j===7)throw Error("grounded singular");[A[j],A[i]]=[A[i],A[j]];let k=A[i][i];for(let c=i;c<9;c++)A[i][c]=div(A[i][c],k);for(let r=0;r<7;r++)if(r!==i){let k=A[r][i];for(let c=i;c<9;c++)A[r][c]=sub(A[r][c],mul(k,A[i][c]));}}
const phi=[[Z,Z],...A.map(r=>[r[7],r[8]])], y=e.map(([u,v],i)=>[0,1].map(d=>div(sub(phi[u][d],phi[v][d]),F(t[i]))));
let Q=[0,1].flatMap(d=>C.map(r=>e.map((_,i)=>i).filter(i=>i!==0).map(i=>mul(F(r[i]),y[i][d]))));
let det=O;
for(let i=0;i<12;i++){let j=i;while(j<12&&!Q[j][i][0])j++;if(j===12)return Z;if(j!==i){[Q[j],Q[i]]=[Q[i],Q[j]];det=mul(det,F(-1));}let q=Q[i][i];det=mul(det,q);for(let r=i+1;r<12;r++){let c=div(Q[r][i],q);for(let s=i;s<12;s++)Q[r][s]=sub(Q[r][s],mul(c,Q[i][s]));}}
return det;
}

function point(k){let t=Array.from({length:13},(_,i)=>i+1);t[3]=k;t[4]=9-k;return determinant(t);}
let coeff=Array(6).fill(Z);
for(let k=1;k<=6;k++){let x=F(k,9),p=[O],den=O;for(let j=1;j<=6;j++)if(j!==k){let y=F(j,9),next=Array(p.length+1).fill(Z);for(let h=0;h<p.length;h++){next[h]=sub(next[h],mul(p[h],y));next[h+1]=add(next[h+1],p[h]);}p=next;den=mul(den,sub(x,y));}
let k0=div(point(k),den);for(let i=0;i<6;i++)coeff[i]=add(coeff[i],mul(k0,p[i]));}
function val(x){let z=Z;for(let i=5;i>=0;i--)z=add(coeff[i],mul(z,x));return z;}
const matched=[7,8].every(k=>val(F(k,9)).join('/')===point(k).join('/'));
let area=Z;for(let i=0;i<6;i++)area=add(area,div(coeff[i],F(i+1)));
let tv=Array.from({length:13},(_,i)=>i+1);
let M=C.map(a=>C.map(b=>F(a.reduce((s,v,i)=>s+v*b[i]*tv[i],0))));
let detM=O;for(let i=0;i<6;i++){let j=i;while(j<6&&!M[j][i][0])j++;if(j===6)throw Error("singular");if(j!==i){[M[j],M[i]]=[M[i],M[j]];detM=mul(detM,F(-1));}let q=M[i][i];detM=mul(detM,q);for(let k=i+1;k<6;k++){let z=div(M[k][i],q);for(let c=i;c<6;c++)M[k][c]=sub(M[k][c],mul(z,M[i][c]));}}
console.log({matched,coeff:coeff.map(x=>x.join('/')), at1:point(1).join('/'),at8:point(8).join('/'),intQ:area.join('/'),detM:detM.join('/'),intDensity:div(mul(F(9),area),mul(detM,detM)).join('/')});

```
