"use strict";
const add=(A,B,k=1n)=>Array.from({length:Math.max(A.length,B.length)},(_,i)=>(A[i]??0n)+k*(B[i]??0n));
function mul(A,B){let C=Array(A.length+B.length-1).fill(0n);A.forEach((a,i)=>B.forEach((b,j)=>C[i+j]+=a*b));return C}
const A=[1n,1n],B=[0n,1n],D=[1n,-1n],A2=mul(A,A),B2=mul(B,B),S=add(A,B),N=add(A,B,2n),V=add(A2,B2);
const T4=mul(D,add(mul(N,V).map(x=>4n*x),mul(S,add(A2.map(x=>40n*x),B2,32n)),-1n));
const T6=mul(D,mul(S,add(add(mul(A2,A2),mul(A2,B2)),mul(B2,B2)))).map(x=>16n*x);
if(3n*T4[0]+T4[2]+3n*T4[4]!==192n)throw Error("quartic");
if(5n*T6[0]+T6[2]+T6[4]+5n*T6[6]!==-336n)throw Error("sextic");
// I_n=a_n+b_n log4, represented with a common denominator per n.
let a=0n,b=1n,d=3n,stored=[];
for(let n=1n;n<=6n;n++){[a,b,d]=[d-a*n,-b*n,3n*n*d];stored[Number(n)]=[a,b,d]}
const fold=i=>{let [n,d]=[0n,1n];for(let [k,m] of [[5n,4],[-36n,5],[42n,6]]){let v=stored[m];[n,d]=[n*v[2]+k*v[i]*d,d*v[2]]}return [n,d];};
let [n,d0]=fold(0);if(972n*n!==133n*d0)throw Error("rational");
[n,d0]=fold(1);if(729n*n!==65n*d0)throw Error("log");
if((133n*8n-972n)*15n*256n*7n<=22n*(7n+2n)*972n*8n)throw Error("tail lower");
console.log("angular moments, elementary m=1 link and signed tail verified");
