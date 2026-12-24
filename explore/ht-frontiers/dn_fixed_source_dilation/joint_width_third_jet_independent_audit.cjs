
'use strict';
const eq=(a,b)=>a.length===b.length&&a.every((x,i)=>x===b[i]);
const A=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0)+(b[i]||0));
const M=(a,b)=>a.reduce((s,c,i)=>A(s,[...Array(i).fill(0),...b.map(x=>x*c)]),[]);
const sc=(a,k)=>a.map(x=>x*k),pow=(a,n)=>n===0?[1]:M(a,pow(a,n-1));
function mkpoly(n){
 const all=[[[1]]];
 function add(y,p,k,t){for(let i=0;i<p.length;i++)y[i+k]=(y[i+k]||0)+t*p[i];}
 for(let r=0;r<3;r++){
  const a=all[r],b=Array.from({length:r+2},()=>Array(r+2).fill(0));
  for(let j=0;j<=r;j++){
   add(b[j],a[j],0,n+2-r+2*j);add(b[j],a[j],1,-2*(n+5)-2*j);
   for(let k=1;k<a[j].length;k++){b[j][k]+=2*k*a[j][k];b[j][k+1]-=2*k*a[j][k];}
   add(b[j+1],a[j],0,j===0?2:-2);add(b[j+1],a[j],1,j===0?-2:2);
  }
  all.push(b);
 }
 const q=[[ (n+1)*(n+2),-2*(n+5)*(2*n+5),4*(n+5)*(n+6)],
  [2*(2*n+5),-2*(6*n+29),8*(n+6)],[-4,8,-4]];
 if(q.some((row,i)=>row.some((v,k)=>v!==all[2][i][k])))throw Error("integer width recurrence parity "+n);
 return all;
}
let count=0;
for(let n=0;n<=100;n+=2){
 const S=[n+2,-2*(n+5)],S1=[-(n+2),-2*(n+5),4*(n+5)],S2=[2*(n+2),0,12*(n+5),-16*(n+5)],
 H=[2,-2],H1=[-2,-2,4],H2=[4,0,12,-16], h2=pow(H,2),h3=pow(H,3),
 a0=A(A(pow(S,3),sc(M(S,S1),3)),S2),
 a1=A(A(sc(M(A(pow(S,2),S1),H),3),sc(M(S,A(H1,h2)),3)),A(H2,A(sc(M(H,H1),3),h3))),
 a2=sc(A(A(M(S,h2),M(H,H1)),h3),-3), a3=h3,
 rows=mkpoly(n)[3];
 if(![a0,a1,a2,a3].every((x,i)=>eq(x,rows[i])))throw Error("independent order-three source parity "+n);
 count++;
}
let geometry=0;
for(const s of [-1n,1n])for(const f of [-3n,0n,2n,11n])for(const e of [0n,2n,5n])for(const g of [1n,4n]){
 const A0=f*(-(e**3n)+3n*e*g)+3n*(e+s)*(e**2n-g)-3n*g*e;
 const B0=(3n-f)*e**3n+3n*(f-2n)*e*g+3n*s*(e**2n-g);
 if(A0!==B0)throw Error("angular third Leibniz");
 geometry++;
}
console.log(JSON.stringify({sourceThirdExactPolynomialParity:count,angularThirdIntegerFixtures:geometry}));
