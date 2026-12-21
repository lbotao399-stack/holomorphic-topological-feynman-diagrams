# Exact rank-one integration of the split-spoke resistance: positive deletion period

Scope: the positive determinant projector on the spoke-split W6 packet from period_w6_positive_projector_reduced_rational_series.md. The split spoke is 04 oriented from hub 0 to rim 4, mark/gauge 01. After integrating its fraction p the positive ε¹² coefficient was
M=(1/11)∫ r R(r,t)^2/U(r,t)^2 dr d^(10)t,
where r is the reunited 04 resistance, all other nongauge retained resistances t are positive, and R is the W6 bordered determinant (eleven original-current columns plus the transverse constant column (0,c)). The W6 plus source is the frozen balanced vector λ⁺, the normalized minus source is δ₄−δ₀, and c is the cycle column of 04. This note integrates r exactly with no cutoff and reduces to a positive period on the **deleted five-loop graph**.

## Rank-one formula and exact beta integral
At fixed positive t set r=0 formally. Let M₀ be the resulting W6 cycle matrix, U₀=det M₀, and v_j=C_:j^T M₀^(-1)c, κ=v_e>0, e=04. M₀ is positive definite: a cycle flow supported only on one non-loop edge must vanish, hence the other positive resistances already give a definite quadratic form on cycle space. Write q_r=1+κr and a_r=r/q_r. By the determinant lemma and Sherman–Morrison applied to the cycle Kirchhoff system,
U(r)=U₀ q_r,
y_j^±(r)=y_j^±(0)−a_r v_j y_e^±(0).
For normalized minus sources δ₄−δ₀ all current flows through the short at r=0: y_e^−(0)=−1, y_j^−(0)=0 for j≠e. This satisfies the source and cycle equations, hence is unique. Thus y_j^−(r)=a_r v_j for j≠e, and y_e^−(r)=−1/q_r.

In R clear the lower block of the e column by adding y_e^− times a suitable signed amount of the constant border column; this does not change the determinant. The e column is now (c y_e^+(0)/q_r,0). Add y_e^+(0) times each corresponding minus row to the plus row. This restores the upper blocks of every non-e physical column to their r=0 values, and adds upper block c y_e^+(0) to the constant border column. Subtract q_r times the cleared e column from the border to restore border (0,c). The remaining lower blocks of non-e physical columns are exactly a_r C_:j v_j. Pull out 1/q_r from the e column and a_r^5 from the five lower physical directions (factor a_r from all six lower rows and 1/a_r back from the border). Therefore
R(r,t)=(a_r^5/q_r) B(t)
with B independent of r. This proof does not divide by y_e^+(0), so applies also when the coefficient vanishes.

It follows that the r dependence is exactly r^11/(1+κr)^14, and
∫₀∞ r^11/(1+κr)^14 dr = κ^(−12) Beta(12,2)=κ^(−12)/156.
Consequently M=1/1716 ∫ B(t)^2/[U₀(t)^2 κ(t)^12] d^(10)t, a positive exact reduction by Tonelli. Neither endpoint in r requires subtraction. There is also an exact conditional law: after normalization at fixed outside t, x=κr/(1+κr) has Beta(12,2) density 156 x^11(1−x); if B=0 the entire fiber is zero. No numerical integration is used.

## Cancel the rank-one normalization using the actual deleted graph
Let G_d=W6 minus 04, U_d its cotree polynomial, and use the same gauge 01. This is itself a legal five-loop product forest: after removing hub 0 and rim 1 its five vertices form a rim path, with four hub spokes and the two endpoint spokes to rim 1. Choose a unimodular W6 cycle basis whose first five cycles form a deletion cycle basis, and whose last cycle passes through e once. Then c is the last unit vector. Its existence follows by choosing a spanning tree in G_d: e is one complementary edge, and all other fundamental cycles avoid it. The upper 5×5 block of M₀ is the deletion cycle matrix, hence κ=U_d/U₀ by the diagonal cofactor identity.

The vector v=CᵀM₀^(-1)c is a circulation with v_e=κ; its restriction divided by κ to G_d has balanced source δ₄−δ₀ and obeys all deletion cycle laws. Therefore it is exactly the fixed deleted minus response z. The plus currents at r=0, restricted to G_d, have sources λ⁺+s(δ₄−δ₀), where s=y_e^+(0) is the shorted-spoke current and the sign follows from B_e=δ₀−δ₄. At fixed t these currents equal the deletion plus currents for λ⁺ plus s z.

In B use the cycle basis with c the last unit vector. Laplace-expand along the e column (only the last plus row, with entry s) and the constant border (only the last minus row). This leaves the 10×10 determinant from nongauge deletion edge columns with upper currents at r=0 and lower currents κ z. Factor κ⁵ from its five transverse rows, then remove the plus-source shift by subtracting s times each corresponding z-row from its plus row. Thus, up to a sign that disappears on squaring,
B=s κ⁵ Q_d,
where Q_d is the ordinary ten-row current-area cofactor on **G_d at fixed plus sources λ⁺ and fixed minus source δ₄−δ₀**. No differentiation of the resistance-dependent source is involved in this determinant row operation. Since U₀²κ²=U_d², the complete exact reduction is
**M= (1/1716) ∫_(G_d,t01=1) s(t)² Q_d(t)²/U_d(t)² d^(10)t.**
The short current can also be computed entirely on G_d: s=V_drop(λ⁺)/R_eff(0,4), where V_drop is φ₀−φ₄ at the fixed plus sources. Indeed adding s times the δ₄−δ₀ response changes that drop by −sR_eff, and the short sets it to zero. The residual factor is an effective-network current, not asserted to be a polynomial original-current insertion on G_d. This is a nontrivial analytic dimension reduction with cancellation of the intermediate contraction denominator. No zeta classification or value of the final ten-dimensional period is inferred.

## Exact local replay
Keep each other original resistance at its previous rational witness value (spokes/rims t_e=e_index+1), identify r=t0x+tx4, and choose p=1/2. Positive r=2,4,6,8 are replayed by the exact grounded current determinant and the known p⁵ factor. One gets U₀=13511639, U_d=1971201, and the identical recovered B in all four cases:
−1133757548855967828032609458320000/6084826510202498781369051634971481036394161.
This is a local exact normalization check only; the all-t proof above comes from the rank-one formula. Exact sibling checker source is appended below (replace text by console.log standalone):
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


function detM(r){let t=Array.from({length:13},(_,i)=>i+1);t[3]=r;t[4]=0;
let M=C.map(a=>C.map(b=>F(a.reduce((s,v,i)=>s+v*b[i]*t[i],0)))),P=O;
for(let i=0;i<6;i++){let q=M[i][i];if(!q[0])throw Error("zero pivot");P=mul(P,q);for(let j=i+1;j<6;j++){let h=div(M[j][i],q);for(let k=i+1;k<6;k++)M[j][k]=sub(M[j][k],mul(h,M[i][k]));}}return P;}
let U0=detM(0),V=sub(detM(1),U0),kappa=div(V,U0);
let rows=[];
for(let k of [1,2,3,4]){let t=Array.from({length:13},(_,i)=>i+1);t[3]=k;t[4]=k;
let R=mul(determinant(t),F(32)), q=add(O,mul(F(2*k),kappa)),a=div(F(2*k),q),B=div(mul(R,q),F(a[0]**5n,a[1]**5n));rows.push({r:2*k,R:R.join('/'),B:B.join('/')});}
console.log({U0:U0.join('/'),V:V.join('/'),kappa:kappa.join('/'),rows});
```
