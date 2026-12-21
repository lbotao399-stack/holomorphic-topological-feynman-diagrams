"use strict";
const PR=[10007,10009], CAP=100,LIM=80;
function gcd(a,b){while(b){let r=a%b;a=b;b=r}return a}
function inv(a,p){let r=p,t=0,s=1;while(a){let q=Math.floor(r/a),m=r%a;[r,a]=[a,m];[t,s]=[s,t-q*s];}if(r!==1)throw Error("inverse");return (t%p+p)%p;}
const I=PR.map(q=>Array.from({length:CAP+1},(_,p)=>p?inv(p*p%q,q):0));
function visit(lo,hi){
 let domains=0,points=0,shells=0,ver=0,res=0,only=0,candidates=0,pass=[0,0],exact=0,witness=[],short=[];
 for(let A=lo;A<=hi;A++)for(let B=1;B<=LIM;B++){
  if(gcd(A,B)!==1)continue;
  domains++;
  const bound=Math.min(A,B)*CAP*CAP,ss=new Map();
  for(let p=0;p<=CAP&&B*p*p<=bound;p++)for(let n=0;n<=CAP;n++) {
   const N=B*p*p+A*n*n;if(N>bound)break;if(N===0)continue;
   points++;let a=ss.get(N);if(a===undefined){a={v:false,h:false,r:false,l:[]};ss.set(N,a);}
   if(!p)a.v=true;else if(!n)a.h=true;else {if(p===2*n)a.r=true;a.l.push(p);}
  }
  for(let [N,a] of ss){
   shells++;if(a.v){ver++;continue}if(a.r){res++;}if(!a.l.length){only++;continue}
   candidates++;let L=a.l.length,H=+a.h,C=160*L-61*H,S=a.l.reduce((s,p)=>s+p*p,0),valid=true;
   for(let j=0;j<PR.length;j++){
    let q=PR[j], nn=N%q,bb=B%q,s=S%q,h=a.l.reduce((u,p)=>(u+I[j][p])%q,0);
    let v=(30*nn*nn*h+(C%q)*bb*nn-312*bb*bb*s)%q;
    if(v!==0){valid=false;break} pass[j]++;
   }
   if(!valid)continue;exact++;
   let P=a.l.reduce((s,p)=>s*BigInt(p*p),1n),NN=BigInt(N),BB=BigInt(B);
   let v=30n*NN*NN*a.l.reduce((s,p)=>s+P/BigInt(p*p),0n)+(BigInt(C)*BB*NN-312n*BB*BB*BigInt(S))*P;
   if(v===0n)witness.push({A,B,N,L:a.l,H});
   else short.push({A,B,N,L:a.l,H});
  }
 }
 return {lo,hi,domains,points,shells,ver,res,only,candidates,pass,exact,witness,short};
}
const rows=Array.from({length:8},(_,i)=>visit(10*i+1,10*i+10));
const out=rows.reduce((t,u)=>{for(const k of ["domains","points","shells","ver","res","only","candidates","exact"])t[k]=(t[k]||0)+u[k];t.pass=t.pass.map((x,j)=>x+u.pass[j]);t.witness.push(...u.witness);t.short.push(...u.short);return t;},{pass:[0,0],witness:[],short:[]});
console.log(JSON.stringify({LIM,CAP,PR,rows,out}));


if(out.domains!==3931||out.shells!==19475801||out.candidates!==18850752||out.pass[0]!==124||out.pass[1]!==0||out.witness.length!==0)throw Error("Exhaustive corrected receipt mismatch");