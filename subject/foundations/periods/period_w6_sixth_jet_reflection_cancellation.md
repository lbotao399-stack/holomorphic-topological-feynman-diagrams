# An exact global odd-source cancellation in a nonzero W6 sixth-jet packet

Keep the same legal subdivided wheel graph, ordered edges (01,02,03,04,05,06,12,2x,x3,34,45,56,61), grounded hub 0, subdivision x=7, positive projective network convention and tree as in the earlier split-fiber notes. This is a **bare sourced-network area** result (no original-current insertions).

The unmarked graph reflection ρ exchanges rim pairs 1↔4, 2↔3, 5↔6, fixes hub/x, and induces exactly six edge transpositions: three spoke pairs plus (12,34), (2x,x3), (45,61). Thus it preserves the positive projective orientation, and the bare d²-current wedge is unaffected by required edge reversals. This reflection moves the distinguished mark 01 to 04; the change of variables here uses only the bare area formula from networks.tex, which depends on the ordered underlying graph, source assignment and currents, and is independent of the name of the marked/gauge edge. It is not a claim of a nontrivial fixed-mark automorphism or a cancellation for arbitrary edge-current words.

## Source symmetry and exact global cancellation
Set source components (vertex order 0,...,7) to
E=(−42,5,5,5,5,11,11,0),   O=(0,−3,−1,1,3,−1,1,0),
λ⁺=E+sO,  λ⁻=ε(−1,0,0,0,0,0,0,1).
Each component is balanced. The reflection fixes E and the transverse vector and sends O to −O. Therefore the full bare integral satisfies K(s,ε)=K(−s,ε) by the even resistance permutation and spinor-source covariance. Absolute convergence of the finite bare moment permits this change of variables in the supplied positive-domain convention. Since the six minus cotree rows depend linearly on ε and the six plus rows linearly on s, K is exactly ε⁶ times a polynomial of degree ≤6 in s. All odd sixth-jet projectors [ε⁶s], [ε⁶s³], [ε⁶s⁵] vanish **globally**. The earlier frozen plus source vector is (E+O)/2, a particular s=1 evaluation up to scale; evenness does not assert that evaluation vanishes.

## A locally nonzero odd projector and exact mirrored sign
Fix r=t2x+tx3=11 and all unsplit resistances 1 except t02=2. Use t01=1 and positive split coordinate order (p,r), p=t2x/r; t04=1 too, so the reflection stays inside this gauge on the two selected slices. Write Q for the signed cofactor multiplied by det(M)^2, as before. Performing the exact p integral at s=±1,±2,±3 and interpolating the three odd coefficients via (P(s)−P(−s))/(2s) as a quadratic in s² gives the contracted Q odd coefficients:
s¹: −323851737752/31229276289135,
s³: +103576803493/124917105156540,
s⁵: −371331961/24983421031308.
At the mirrored base point t03=2, each value is exactly negated. At the reflection-fixed base point with all unsplit resistances 1, all three are zero. The common det M=2486 at either mirrored point and positive split factor r=11 give actual ε⁶s¹ contracted density −80962934438/4386432918295612965 at t02=2. Thus the odd projector is nonzero after integrating the split fibre, and by continuity also on an open region. The exact global zero genuinely comes from reflection pairing of some nonzero signed densities, rather than a pointwise degeneracy.

This provides one delimited signed-integral cancellation, not a sign-definite second polarization or a claim for the even part of the frozen source family. No ζ(9) source match or numerical arithmetic statement follows.

Exact rational replay (standalone replace text by console.log):
```javascript

const e=[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[1,2],[2,7],[7,3],[3,4],[4,5],[5,6],[6,1]];
const tree=[0,1,3,4,5,7,8],ct=e.map((_,i)=>i).filter(i=>!tree.includes(i));
const EP=[-42,5,5,5,5,11,11,0],OP=[0,-3,-1,1,3,-1,1,0],sm=[-1,0,0,0,0,0,0,1]; let sp=EP;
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

function contracted(j,T){function point(k){let t=Array(13).fill(1);if(j>=0)t[j]=T;t[7]=k;t[8]=11-k;return determinant(t);}
const weights=[1072415,-3688993,5922882,-4935542,2132573,-378215];
let area=Z, coeff=Array(6).fill(Z);
for(let k=1;k<=6;k++){let x=F(k,11),p=[O],den=O;for(let j=1;j<=6;j++)if(j!==k){let y=F(j,11),next=Array(p.length+1).fill(Z);for(let h=0;h<p.length;h++){next[h]=sub(next[h],mul(p[h],y));next[h+1]=add(next[h+1],p[h]);}p=next;den=mul(den,sub(x,y));}
let k0=div(point(k),den);for(let i=0;i<6;i++)coeff[i]=add(coeff[i],mul(k0,p[i]));}
for(let i=0;i<6;i++)area=add(area,div(coeff[i],F(i+1)));
const at=k=>{let y=Z;for(let i=5;i>=0;i--)y=add(coeff[i],mul(y,F(k,11)));return y.join('/')};
return {j,T,area:area.join('/'),negative:area[0]<0,matched:[7,8,9,10].every(k=>at(k)===point(k).join('/'))};
}

function odd(j,T){let xs=[1,2,3], vals=[];for(let s of xs){sp=EP.map((e,i)=>e+s*OP[i]);let pp=contracted(j,T);sp=EP.map((e,i)=>e-s*OP[i]);let mm=contracted(j,T);
if(!pp.matched||!mm.matched)throw Error("fiber check");let a=F(...pp.area.split('/')),b=F(...mm.area.split('/'));vals.push(div(sub(a,b),F(2*s)));}
let q=[Z,Z,Z];for(let k=0;k<3;k++){let p=[O],den=O,x=F(xs[k]**2);for(let h=0;h<3;h++)if(h!==k){let y=F(xs[h]**2),z=Array(p.length+1).fill(Z);for(let i=0;i<p.length;i++){z[i]=sub(z[i],mul(p[i],y));z[i+1]=add(z[i+1],p[i]);}p=z;den=mul(den,sub(x,y));}for(let i=0;i<3;i++)q[i]=add(q[i],mul(div(vals[k],den),p[i]));}
return q.map(x=>x.join('/'));}
console.log({t02_2:odd(1,2), t03_2:odd(2,2), symmetric:odd(-1,1)});

```
