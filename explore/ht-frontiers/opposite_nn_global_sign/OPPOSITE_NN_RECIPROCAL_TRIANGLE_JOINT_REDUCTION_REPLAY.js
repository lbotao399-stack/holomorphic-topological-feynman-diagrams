// Exact integer check of every polynomial used in the reciprocal triangle reduction.
const bin=(n,k)=>{let q=1n;for(let j=1;j<=k;j++)q=q*BigInt(n-j+1)/BigInt(j);return q;};
function verify(d,j){
 const hd=2n**BigInt(d-1),P=Array(d+1).fill(0n);P[j]=hd;
 const ip=[1n,0n,-1n,0n],A=ip[j%4],B=ip[(j+3)%4];
 const H=P.map((_,k)=>bin(d,k)*(A*ip[k%4]+B*ip[(k+3)%4]));
 let rr=P.map((v,k)=>v-H[k]),R=Array(Math.max(0,d-1)).fill(0n);
 for(let k=0;k<d-1;k++){R[k]=rr[k];rr[k]-=R[k];rr[k+2]-=R[k];}
 if(rr.some(v=>v!==0n))throw Error("harmonic remainder");
 let fx=Array(d).fill(0n),fy=Array(d).fill(0n),den=hd*BigInt(d)*BigInt(d>=2?d-1:1);
 let fac=BigInt(d>=2?d-1:1);
 for(let k=0;k<d;k++){fx[k]-=H[k]*BigInt(d-k)*fac;fy[k]-=H[k+1]*BigInt(k+1)*fac;}
 for(let k=0;k<R.length;k++){fx[k]+=BigInt(d)*R[k];fy[k+1]+=BigInt(d)*R[k];}
 let div=Array(Math.max(0,d-1)).fill(0n);
 for(let k=0;k<div.length;k++) div[k]=BigInt(d-1-k)*fx[k]+BigInt(k+1)*fy[k+1];
 let top=Array(d+1).fill(0n);
 for(let k=0;k<div.length;k++){top[k]+=div[k];top[k+2]+=div[k];}
 for(let k=0;k<d;k++){top[k]-=fx[k];top[k+1]-=fy[k];}
 if(top.some((v,k)=>v!==BigInt(k===j?1:0)*den))throw Error("top moment identity");
 if(div.some((v,k)=>v!==R[k]*BigInt(d*d)))throw Error("lower moment identity");
}
for(let d=1;d<=5;d++)for(let j=0;j<=d;j++)verify(d,j);
console.log("20 homogeneous monomial reductions verified exactly");
