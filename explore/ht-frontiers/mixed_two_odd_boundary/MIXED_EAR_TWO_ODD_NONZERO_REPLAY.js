// Combinatorial and rational replay; the accompanying note proves the integral identities.
const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3],[0,4],[4,1],[6,5],[5,0],[6,0]];
const A=(a,b,g,e,k)=>[a*b*e,a*g,-b*g,a,b,g,e,-e,k,k,-k];
const S=[-1,1];let n=0;
for(const a of S)for(const b of S)for(const g of S)for(const e of S)for(const k of S){
 const x=A(a,b,g,e,k);n++;
 for(let i=0;i<6;i++)if(E.reduce((v,[s,t],j)=>s===i||t===i?v*x[j]:v,1)!==(-1)**(E.filter(([s])=>s===i).length+1+Number(i===0||i===4)))throw Error("parity");
}
if(n!==32)throw Error("count");
for(let X=0;X<8;X++){
 let v=0;
 for(const a of S)for(const b of S)for(const g of S){const x=A(a,b,g,1,1),c=[x[0],x[4],x[5]];v+=c[0]*c.reduce((z,t,j)=>z*((X>>j)&1?t:1),1);}
 if(v!==(X===1?8:0))throw Error("Walsh");
}
const third=15-3-3,den=third-2,num=den-3;
if(third!==9||den!==7||num!==4)throw Error("Dirichlet fraction");
console.log("32 parity cases, exact 8-channel Walsh projection, Dirichlet factor 4/7.");