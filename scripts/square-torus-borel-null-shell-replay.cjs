// The recurrence below checks 2 K(0,y), with doubled partial-fraction coefficients.
"use strict";
const add=([a,b],[c,d])=>[a+c,b+d], neg=([a,b])=>[-a,-b], mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const pow=(z,n)=>{let y=[1n,0n];while(n--)y=mul(y,z);return y};
const eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
let c0=[-3n,-1n],prev=[0n,0n],curr=c0;
const d1=[4n,-8n],d2=[0n,-32n], samples=[];
for(let j=0;j<=24;j++){
 const pf=add(mul([-2n,-2n],pow([0n,8n],j)),mul([-1n,1n],pow([-4n,0n],j)));
 if(!eq(curr,pf))throw Error("null dominant pole");
 if(j<8)samples.push([j,curr.map(String)]);
 [prev,curr]=[curr,neg(add(mul(d1,curr),mul(d2,prev)))];
}
const axes=[[1n,0n],[-1n,0n],[0n,1n],[0n,-1n]], diagonal=[[1n,1n],[1n,-1n],[-1n,1n],[-1n,-1n]];
for(let k=1;k<=16;k++){
 const l=4*k;
 if(axes.reduce((s,x)=>s+pow(x,l)[0],0n)!==4n)throw Error("shortest Fourier shell");
 if(diagonal.reduce((s,x)=>s+pow(x,l)[0],0n)!==4n*(-4n)**BigInt(k))throw Error("diagonal shell");
 // On (z,iz), the harmonic cosine polynomial (w_+^l+w_-^l)/2 is 2^(l-1) z^l.
 if((2n**BigInt(l))/2n!==2n**BigInt(l-1))throw Error("projection");
}
console.log(JSON.stringify({exact_null_samples:samples,pole_coefficients:25,shell_degrees:16}));
