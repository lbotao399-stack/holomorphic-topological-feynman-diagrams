# Explicit positive- and negative-volume boxes after frozen W6 split integration

Same frozen sixth-jet graph, source packet, orientation and notation as period_w6_sixth_jet_signed_fibre.md: edges (01,02,03,04,05,06,12,2x,x3,34,45,56,61), t01=1, source plus (−21,1,2,3,4,5,6,0), minus (−1,0,0,0,0,0,0,1) for the ε⁶ coefficient, and tree indices (0,1,3,4,5,7,8). Split p=t2x/r with r=t2x+tx3, and use positive coordinate order (p,r) in those two resistance slots. Put Q=det stacked C_:e y_e^±, omitting gauge edge e=0, so the contracted base density is r det(M)^(-2) ∫₀¹ Q dp with M=C diag(t) Cᵀ and a positive prefactor independent of p.

## Exact opposing values with a single resistance variation
In both cases fix r=11 and all unsplit resistances other than t02 equal to 1. Exact rational computation gives:
* t02=1: ∫₀¹Q dp=1289209/131072000000, det M=1760, contracted signed density +1289209/36909875200000000.
* t02=2: ∫₀¹Q dp=−525669261/33311228041744, det M=2486, contracted signed density −525669261/18715447118061281984.

Because the x source is purely transverse, the plus cotree currents are p-independent and all minus cotree currents are affine in p after split elimination. A top-form wedge must take dp from one minus row, so the area coefficient is a polynomial of degree ≤5 in p. The positive orientation Jacobian r and det(M)^2 are p-independent, making Q degree ≤5 too. The replay solves the grounded Laplacian exactly and determines this polynomial from p=k/11, k=1,...,6, checking the four further points k=7,...,10; integration of the polynomial is exact.

## Explicit 11-dimensional sign boxes
Put an open coordinate box of sup radius 10^(-35) around each of the two base points just described, using the ten free unsplit resistances other than the gauge and the summed r as the 11 coordinates. All nonsplit cotree resistances are at least 1/2 on the boxes; since the cotree block of C is the identity, M≥(1/2)I for every p∈(0,1), and ∥M^(-1)∥₂≤2 uniformly.

Each current magnitude is bounded by total positive injection for its coordinate, here |y⁺_e|≤21 and |y⁻_e|≤1. Proof: any nonzero current crosses some cut at an intermediate electric potential, every other crossing current in that cut points outward, and their sum is the net source in the high-potential vertex set, at most the total positive source. The derivative formula at fixed sources is
∂y/∂t_j = −Cᵀ M^(-1) C_:j y_j.
Use ∥C∥₂≤∥C∥_F≤√78<9, ∥C_:j∥₂≤√6<3 to bound the derivative vector in each spinor by 54|y_j|. The derivative in r with p fixed is a convex combination of the two split-edge derivatives, so the same uniform bounds 1134 for plus and 54 for minus apply. A stacked Q column has norm <66 and its derivative column has norm <3500 by these estimates. The derivative of a 12-column determinant is the sum of its 12 single-column derivatives; Hadamard gives each partial bound 12·3500·66^11. Thus for the 11-coordinate sup ball the integral ∫Q dp has Lipschitz bound <11·12·3500·66^11<10^28, uniformly in p; the estimates follow on p∈(0,1) and suffice for the whole integral. The declared radius therefore changes ∫Q dp by less than 10^(-7), while at each center its absolute value exceeds 10^(-6). Both explicit 11-dimensional boxes retain the strict center signs. The positive prefactor r det(M)^(-2) does not change this. This establishes two positive-measure regions of opposite sign for the *contracted* sixth-jet density, not just the uncontracted p integrand.

## Optional one-coordinate rational form
On the one-coordinate line s=t02, all other reduced resistances fixed as above, M(s)=M(1)+(s−1)c cᵀ with c the 02 cycle column. Its determinant gives κ=cᵀM(1)^(-1)c=33/80 and q(s)=1+κ(s−1), a(s)=(s−1)/q(s). Each edge current satisfies y_j(s)=y_j(1)−a(s) [C_:jᵀM(1)^(-1)c] y_02(1). Thus the 02 stacked Q column factors out 1/q; the other column variations lie in a six-dimensional subspace also containing that column. After it is held fixed, determinant multilinearity gives degree ≤5 in a. This yields a short exact univariate rational form for q∫Qdp if desired, but the box proof does not need it.

These results disprove pointwise positivity of the contracted density for this frozen packet. They do not determine the relative global positive and negative masses, the full signed graph integral, or any ζ(9) realization.

Exact two-point signed replay:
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

function contracted(j,T){function point(k){let t=Array(13).fill(1);if(j>=0)t[j]=T;t[7]=k;t[8]=11-k;return determinant(t);}
const weights=[1072415,-3688993,5922882,-4935542,2132573,-378215];
let area=Z, coeff=Array(6).fill(Z);
for(let k=1;k<=6;k++){let x=F(k,11),p=[O],den=O;for(let j=1;j<=6;j++)if(j!==k){let y=F(j,11),next=Array(p.length+1).fill(Z);for(let h=0;h<p.length;h++){next[h]=sub(next[h],mul(p[h],y));next[h+1]=add(next[h+1],p[h]);}p=next;den=mul(den,sub(x,y));}
let k0=div(point(k),den);for(let i=0;i<6;i++)coeff[i]=add(coeff[i],mul(k0,p[i]));}
for(let i=0;i<6;i++)area=add(area,div(coeff[i],F(i+1)));
const at=k=>{let y=Z;for(let i=5;i>=0;i--)y=add(coeff[i],mul(y,F(k,11)));return y.join('/')};
return {j,T,area:area.join('/'),negative:area[0]<0,matched:[7,8,9,10].every(k=>at(k)===point(k).join('/'))};
}
console.log([contracted(-1,1),contracted(1,2)]);

```
