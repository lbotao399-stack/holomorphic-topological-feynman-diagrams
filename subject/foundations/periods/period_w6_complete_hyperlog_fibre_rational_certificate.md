# Complete rationally certified hyperlog fibre at one fixed W6 base point

Scope: the verified positive marked-projector reduction on five-loop deletion G_d=W6 minus spoke04. This evaluates, by a certified rational interval rather than expansion of a large hyperlog endpoint expression, one **complete** remaining x,p,y fibre: set reunited rim35 resistance r=1 in H=W5, and all other retained resistances except x=t02 and y=t03 to 1, including gauge t01. Integrate x,y over (0,∞), p=t34/r over (0,1); the factor 1/1716 from the previous exact reductions is included. The seven remaining coordinates are fixed at this one rational fixture. No additional dimension or named constant is claimed.

## Compact exact integrand
Write a=x/(1+x), b=y/(1+y), and q=(1−a)(1−b). In G_d use original edge order (01,02,03,05,06,12,23,34,45,56,61), with resistances (1,x,y,1,1,1,1,p,1−p,1,1); balanced sources λ⁺=(-16,1,2,3,5,3,2), λ⁻=(-1,0,0,0,1,0,0). The exact rational Kirchhoff cofactor is Q_d. Let U_d be its cotree determinant, U₀ the polynomial of augmented W6 with virtual spoke04 shorted, and s the corresponding oriented short current. Put
Uhat=q U_d, Vhat=q U₀, Nhat=q^4 U_d^5 Q_d, Shat=q U₀ s.
Then the entire fibre is
(1/1716)∫_[0,1]^3 [(1−a)(1−b) Nhat Shat]^2/(Uhat^12 Vhat²) da db dp.
This follows from the two compactification Jacobians dxdy=q^−2 da db and the powers already derived in the deletion formula; the p,r Jacobian contributes r=1.

These four quantities really are polynomials: U_d,U₀,U₀s are individually affine in each t02,t03 from the tree mixture, and have degrees in p respectively 0,≤2,≤2. For Q_d the previous single-edge rank-one argument applies separately to x and y: U_d^5Q_d has degree ≤4 in each before compactification. The degree ≤4 in p follows from the degree-two source alignment and area wedge proof. Separate degree bounds imply the joint multidegree polynomial by successive exact one-variable interpolation; no empirical degree assumption is used. Multiplication by the stated powers of q produces degrees (1,1,0), (1,1,2), (4,4,4), (1,1,2) in the appropriate order. Their coefficients are recovered by rational tensor interpolation, with 125 cofactor samples for Nhat and two exact off-grid checks.

For reproducibility three of the compact polynomials are small:
Uhat=21+13a+13b−15ab;
Vhat=21p−13p²+21b−13bp+13ap−8ap²+13ab−29abp+13abp²;
Shat=−136p+65p²−199b+104bp−87ap+40ap²−185ab+235abp−65abp².
Nhat has 72 nonzero integer power coefficients, recreated exactly in the checker below. To compute Shat in the checker, solve the deletion plus and minus sources: the virtual effective resistance is φ₄^−, the oriented plus drop is −φ₄^+, and hence U₀=U_d φ₄^−, U₀s=−U_d φ₄^+. This avoids solving the constrained short graph for every node.

## Certified complete interval, including corner with zero compact denominator
Subdivide [0,1]^3 into N^3 equal rational boxes. The squared numerator is a polynomial of individual degree ≤12. Compute its integral exactly on each box from power antiderivatives; evaluate denominator bounds by the four bilinear corners for Uhat, and the twelve tensor Bernstein coefficients for Vhat. On each a,b corner the quadratic p Bernstein coefficients on a box are f(lo), 2f(mid)−[f(lo)+f(hi)]/2, f(hi). Their global min/max bracket Vhat over the whole box by the basis positivity.

There is a real corner issue: Vhat=0 on b=p=0. Boxes touching it have zero lower Bernstein bound, so cannot be bounded by dividing by it. Instead use the independent uniform short-current bound 5≤|s|≤16 for this frozen packet, valid everywhere in the open cube. In the augmented graph with 04 shorted, the free rim vertices have nonnegative plus potentials, since all have nonnegative injections and hub/4 is ground. Kirchhoff at rim4 gives s=−5−φ₃/t34−φ₅/t45, hence |s|≥5. Its magnitude is at most16 by a potential cut and total positive injection, also in the short limit. Therefore use 25 and 256 times the exact integral of [(1−a)(1−b)Nhat]^2/Uhat^12, with denominator bounds, as independent lower and upper estimates **on every box**, including the corner. Intersect these with the Vhat-based bounds wherever they are available; no boxes or limits are omitted. All arithmetic is BigInt rational, with outward rounding of each final box fraction to a common denominator 10^45 before summation.

At subdivision N=8 the complete fibre lies in the rigorous rational interval
[394539350110652974004660748477507, 1066313825430192200584390593966378]/10^45,
approximately [3.94539·10^(−13), 1.06632·10^(−12)] only as a display convenience. All 512 boxes contribute; the eight with a vanishing lower Bernstein bound for Vhat use the short-current estimate instead. Coarser N=1 and N=4 intervals are reproduced below. This is deliberately a compact controlled evaluation by an enclosing interval of the entire hyperlog fibre, not a floating quadrature, evaluation of the remaining seven-dimensional period, or classification of the hyperlog endpoint constants.

Exact ECMAScript reference checker, standalone replace text by console.log:
```javascript

const gg=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a};
const F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b;}let g=gg(a,b);return [a/g,b/g]};
const Z=F(0),O=F(1),B=(x,y)=>x[0]*y[1]<y[0]*x[1],add=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),sub=(x,y)=>F(x[0]*y[1]-y[0]*x[1],x[1]*y[1]),mul=(x,y)=>F(x[0]*y[0],x[1]*y[1]),div=(x,y)=>F(x[0]*y[1],x[1]*y[0]),pow=(x,n)=>F(x[0]**BigInt(n),x[1]**BigInt(n));
const E=[[0,1],[0,2],[0,3],[0,5],[0,6],[1,2],[2,3],[3,4],[4,5],[5,6],[6,1]],tree=[0,1,2,4,7,8],ct=E.map((_,i)=>i).filter(i=>!tree.includes(i)),sp=[-16,1,2,3,5,3,2],sm=[-1,0,0,0,1,0,0];
function cy(i){let [u,v]=E[i],out=Array(E.length).fill(0);out[i]=1;function dfs(x,t,old){if(x===t)return [];for(let j of tree){let [a,b]=E[j];if(x!==a&&x!==b)continue;let z=x===a?b:a;if(z===old)continue;let p=dfs(z,t,x);if(p)return [[j,x===a?1:-1],...p];}return null;}for(let [j,s]of dfs(v,u,-1))out[j]=s;return out;}
const C=ct.map(cy);
function det(M){let d=O;for(let i=0;i<M.length;i++){let j=i;while(j<M.length&&!M[j][i][0])j++;if(j===M.length)return Z;if(j!==i){[M[j],M[i]]=[M[i],M[j]];d=mul(d,F(-1));}let q=M[i][i];d=mul(d,q);for(let j=i+1;j<M.length;j++)if(M[j][i][0]){let q1=div(M[j][i],q);for(let k=i+1;k<M.length;k++)M[j][k]=sub(M[j][k],mul(q1,M[i][k]));}}return d;}
function sample(a,b,p){const ta=sub(O,a),tb=sub(O,b),t=[O,div(a,ta),div(b,tb),O,O,O,O,p,sub(O,p),O,O], G=Array.from({length:6},()=>Array(8).fill(Z));
for(let i=0;i<E.length;i++){let [u,v]=E[i],z=div(O,t[i]);for(let [j,s] of [[u,1],[v,-1]])if(j)for(let [k,r] of [[u,1],[v,-1]])if(k)G[j-1][k-1]=add(G[j-1][k-1],mul(F(s*r),z));}
for(let i=0;i<6;i++){G[i][6]=F(sp[i+1]);G[i][7]=F(sm[i+1]);}
for(let i=0;i<6;i++){let q=G[i][i];for(let k=i;k<8;k++)G[i][k]=div(G[i][k],q);for(let j=0;j<6;j++)if(j!==i&&G[j][i][0]){let w=G[j][i];for(let k=i;k<8;k++)G[j][k]=sub(G[j][k],mul(w,G[i][k]));}}
let phi=[[Z,Z],...G.map(r=>r.slice(6))],y=E.map(([i,j],k)=>[0,1].map(d=>div(sub(phi[i][d],phi[j][d]),t[k]))),M=C.map(x=>C.map(z=>x.reduce((s,v,j)=>v&&z[j]?add(s,mul(F(v*z[j]),t[j])):s,Z)));
let U=det(M), Q=det([0,1].flatMap(d=>C.map(c=>c.slice(1).map((e,j)=>mul(F(e),y[j+1][d]))))), ab=mul(ta,tb);
return [mul(Q,mul(pow(U,5),pow(ab,4))),mul(F(-1),mul(phi[4][0],mul(U,ab))),mul(U,ab),mul(phi[4][1],mul(U,ab))];}
function lags(d){let x=Array.from({length:d+1},(_,j)=>F(j+1,d+2));let coeff=x.map((z,i)=>{let p=[O],den=O;for(let j=0;j<x.length;j++)if(j!==i){let n=Array(p.length+1).fill(Z);for(let k=0;k<p.length;k++){n[k]=sub(n[k],mul(p[k],x[j]));n[k+1]=add(n[k+1],p[k]);}p=n;den=mul(den,sub(z,x[j]));}return p.map(v=>div(v,den));});return [x,coeff];}
function lcm(a,b){return a*b/gg(a,b)}
function interp(ds,id){let [a,b,c]=ds.map(lags),P=new Map();for(let i=0;i<a[0].length;i++)for(let j=0;j<b[0].length;j++)for(let l=0;l<c[0].length;l++){let s=sample(a[0][i],b[0][j],c[0][l])[id];if(!s[0])continue;
for(let h=0;h<=ds[0];h++)for(let k=0;k<=ds[1];k++)for(let z=0;z<=ds[2];z++){let key=10000*h+100*k+z,v=mul(s,mul(a[1][i][h],mul(b[1][j][k],c[1][l][z])));if(v[0])P.set(key,add(P.get(key)??Z,v));}}
let den=1n;for(let q of P.values())den=lcm(den,q[1]);return {den,cs:[...P].filter(([_,q])=>q[0]).map(([k,q])=>[k,q[0]*(den/q[1])])};}
function val(P,a,b,c){let pa=[O],pb=[O],pc=[O];for(let j=1;j<=12;j++){pa.push(mul(pa[j-1],a));pb.push(mul(pb[j-1],b));pc.push(mul(pc[j-1],c));}
let z=Z;for(let [k,w]of P.cs)z=add(z,mul(F(w,P.den),mul(pa[Math.floor(k/10000)],mul(pb[Math.floor(k/100)%100],pc[k%100]))));return z;}
function polyMul(P,Q){let out=new Map();for(let [i,a]of P.cs)for(let [j,b]of Q.cs)out.set(i+j,(out.get(i+j)??0n)+a*b);return {den:P.den*Q.den,cs:[...out].filter(x=>x[1])};}
let Ps=[interp([4,4,4],0),interp([1,1,2],1),interp([1,1,0],2),interp([1,1,2],3)];
const test=[[F(2,7),F(3,8),F(5,9)],[F(3,7),F(5,9),F(1,7)]].map(abc=>sample(...abc).map((q,j)=>q.join('/')===val(Ps[j],...abc).join('/')));
let P=polyMul(polyMul(Ps[0],Ps[1]),{den:1n,cs:[[0,1n],[10000,-1n],[100,-1n],[10100,1n]]});P=polyMul(P,P);let P0=polyMul(Ps[0],{den:1n,cs:[[0,1n],[10000,-1n],[100,-1n],[10100,1n]]});P0=polyMul(P0,P0);
function moments(lo,hi){let arr=[];for(let j=0;j<=12;j++)arr.push(div(sub(pow(hi,j+1),pow(lo,j+1)),F(j+1)));let d=arr.reduce((z,f)=>lcm(z,f[1]),1n);return [d,arr.map(f=>f[0]*(d/f[1]))];}
function enclosure(N){const S=10n**45n;let los=0n,his=0n,fail=0,grid=Array.from({length:N+1},(_,i)=>F(i,N)),mom=grid.slice(0,N).map((l,i)=>moments(l,grid[i+1]));
for(let i=0;i<N;i++)for(let j=0;j<N;j++)for(let k=0;k<N;k++){let [al,ah,bl,bh,cl,ch]=[grid[i],grid[i+1],grid[j],grid[j+1],grid[k],grid[k+1]],cm=div(add(cl,ch),F(2)),u=[],v=[];
for(let a of [al,ah])for(let b of [bl,bh]){u.push(val(Ps[2],a,b,Z));let c0=val(Ps[3],a,b,cl),c1=val(Ps[3],a,b,cm),c2=val(Ps[3],a,b,ch);v.push(c0,sub(mul(F(2),c1),div(add(c0,c2),F(2))),c2);}
let min=x=>x.reduce((a,b)=>B(a,b)?a:b),max=x=>x.reduce((a,b)=>B(a,b)?b:a),dlo=mul(pow(min(u),12),pow(min(v),2)),dhi=mul(pow(max(u),12),pow(max(v),2));
if(min(u)[0]<=0)throw Error("bad U_d");if(min(v)[0]<=0)fail++;
let [di,mi]=mom[i],[dj,mj]=mom[j],[dk,mk]=mom[k];
function int(R){let N0=0n;for(let [k,w]of R.cs)N0+=w*mi[Math.floor(k/10000)]*mj[Math.floor(k/100)%100]*mk[k%100];if(N0<0n)throw Error("negative area");return F(N0,R.den*di*dj*dk*1716n);}
let area=int(P),area0=int(P0),lo=max([div(area,dhi),div(mul(F(25),area0),pow(max(u),12))]),hi=div(mul(F(256),area0),pow(min(u),12));
if(min(v)[0]>0)hi=min([hi,div(area,dlo)]);
if(B(hi,lo))throw Error("interval invert");los+=(lo[0]*S)/lo[1];his+=(hi[0]*S+hi[1]-1n)/hi[1];
}
return {N,fail,lo:los.toString(),hi:his.toString(),scale:S.toString()};
}
console.log({test,polys:Ps.map(P=>({terms:P.cs.length,den:P.den.toString()})),num:P.cs.length,interval:[1,4,8].map(enclosure)});

```
