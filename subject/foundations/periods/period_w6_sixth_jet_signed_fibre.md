# Frozen W6 sixth jet: exact signed split-fiber contraction and parity audit

This is a follow-up to period_w6_marked_source_projector_obstruction.md. Use the same legal product forest (W6 with rim 23 subdivided by x=7, mark 01), ordered oriented edges (01,02,03,04,05,06,12,2x,x3,34,45,56,61), guard gauge t01=1, hub 0 grounded. Freeze source components λ⁺=(-21,1,2,3,4,5,6,0), λ⁻=ε(-1,0,0,0,0,0,0,1). The bare area is exactly divisible by ε⁶. We evaluate its signed split-fiber integral at one fixed point of the remaining resistances, **not** the full graph integral.

## Exact fibre and signs
All unsplit resistances are 1 and fix r=t2x+tx3=11. Set p=t2x/r, and replace the consecutive resistance slots by (p,r), in that order. Their positive orientation Jacobian is r (since dt2x∧dtx3=r dp∧dr). Let C be the fundamental cycle matrix for tree edge indices (0,1,3,4,5,7,8), from zero. Its cotree comprises indices (2,6,9,10,11,12). In the repository's grouped spinor-row convention, Ω at ε=1 (on t01=1) has density Q(p)/det(M)^2, where Q is the determinant with columns given by the stacked vectors C_:e y_e^+ and C_:e y_e^−, omitting e=0, and M=C diag(t) Cᵀ. The cycle forms defining Ω give this directly. The two split columns of C coincide, so M depends on r only. Direct rational determinant gives det M=1760 at the frozen values.

After eliminating x, plus cotree currents are independent of p because λ_x^+=0, while minus cotree currents are affine in p. In their top area wedge a minus row must supply dp; its dp coefficient is p-independent, and the five remaining minus rows provide degree at most five. Thus the Q(p) cofactor is an exact polynomial of degree at most five (the coordinate Jacobian r and det M are p-constant). Direct exact Kirchhoff solve and determinant at p=k/11 for k=1,...,6 and rational Lagrange interpolation give coefficients from p⁰ through p⁵:
3159/81920000,
99657/1638400000,
−143060913/8192000000,
434941707/6553600000,
−52380993/655360000,
1621851/52428800.
Direct solves at k=7,8,9,10 give exact agreement as independent checks. In particular at (t2x,tx3)=(1,10), Q=−6673337523/119939072000000, while at (10,1) Q=42025473/299847680000. This proves sign change on the same reduced resistance fiber, so no positivity argument for the frozen sixth-jet numerator is possible.

But the signed fiber does not cancel:
∫₀¹Q(p) dp=1289209/131072000000,
and with the positive Jacobian and cycle determinant the exact coefficient density is
(r/det(M)^2)∫₀¹Q(p)dp = 1289209/36909875200000000 >0
at this frozen base point. Hence a universal split-reflection cancellation or assertion that the sixth-order coefficient vanishes after passive series integration is false for this frozen source packet. This does not prove a sign or nonzero value for the remaining 11-dimensional signed base integral.

## Graph symmetry audit
The hub and subdivision vertex are uniquely distinguished by degrees six and two. Suppressing the subdivision vertex reduces any unmarked automorphism to a dihedral wheel symmetry stabilizing rim edge 23. Its only nontrivial element exchanges 2↔3, 1↔4, 5↔6 and fixes x and the hub. Its edge permutation is three spoke swaps and three rim/split swaps (12↔34, 2x↔x3, 45↔61, with 56 fixed), so it is even. The arbitrary reorientations required by this reflection produce no sign in the bare two-dimensional current area, by the repository convention. Moreover it moves mark 01 to 04, so the strictly marked topology has no nonidentity symmetry, and the frozen plus source vector is not invariant under it. Thus this graph symmetry supplies no all-source odd-parity cancellation. Simultaneous linear spinor reflection has area scaling det(S)^6, also not odd. These statements concern graph/spinor parity mechanisms only; they do not exclude other analytic cancellations of the full signed integral.

Exact rational replay (standalone replace text by console.log). This solves the rank-seven grounded Laplacian for both source coordinates, constructs the cotree matrix from the given tree, takes signed Q determinants, and verifies/interpolates the degree-five fiber:
```javascript

const e=[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[1,2],[2,7],[7,3],[3,4],[4,5],[5,6],[6,1]];
const tree=[0,1,3,4,5,7,8],ct=e.map((_,i)=>i).filter(i=>!tree.includes(i));
const sp=[-21,1,2,3,4,5,6,0],sm=[-1,0,0,0,0,0,0,1];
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

function point(k){let t=Array(13).fill(1);t[7]=k;t[8]=11-k;return determinant(t);}
let coeff=Array(6).fill(Z);
for(let k=1;k<=6;k++){let x=F(k,11),p=[O],den=O;for(let j=1;j<=6;j++)if(j!==k){let y=F(j,11),next=Array(p.length+1).fill(Z);for(let h=0;h<p.length;h++){next[h]=sub(next[h],mul(p[h],y));next[h+1]=add(next[h+1],p[h]);}p=next;den=mul(den,sub(x,y));}
let k0=div(point(k),den);for(let i=0;i<6;i++)coeff[i]=add(coeff[i],mul(k0,p[i]));}
function val(x){let z=Z;for(let i=5;i>=0;i--)z=add(coeff[i],mul(z,x));return z;}
const matched=[7,8,9,10].every(k=>val(F(k,11)).join('/')===point(k).join('/'));
let area=Z;for(let i=0;i<6;i++)area=add(area,div(coeff[i],F(i+1)));
let tv=Array(13).fill(1);tv[7]=10;tv[8]=1;
let M=C.map(a=>C.map(b=>F(a.reduce((s,v,i)=>s+v*b[i]*tv[i],0))));
let detM=O;for(let i=0;i<6;i++){let j=i;while(j<6&&!M[j][i][0])j++;if(j===6)throw Error("singular");if(j!==i){[M[j],M[i]]=[M[i],M[j]];detM=mul(detM,F(-1));}let q=M[i][i];detM=mul(detM,q);for(let k=i+1;k<6;k++){let z=div(M[k][i],q);for(let c=i;c<6;c++)M[k][c]=sub(M[k][c],mul(z,M[i][c]));}}
text({matched,coeff:coeff.map(x=>x.join('/')), at1:point(1).join('/'),at10:point(10).join('/'),intQ:area.join('/'),detM:detM.join('/'),intDensity:div(mul(F(11),area),mul(detM,detM)).join('/')});

```
