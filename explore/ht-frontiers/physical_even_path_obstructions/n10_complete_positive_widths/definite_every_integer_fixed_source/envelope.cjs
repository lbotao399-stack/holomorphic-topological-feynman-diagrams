#!/usr/bin/env node
/* Directed positive Bernstein envelope for an exact aligned Newton numerator. */
'use strict';
const fs=require('node:fs'),crypto=require('node:crypto');
const f=process.argv[2];if(!f)throw 'newton input required';
const raw=fs.readFileSync(f),J=JSON.parse(raw),A=J.determinantRawA.map(BigInt),D=J.determinantRawD.map(BigInt),scl=BigInt(J.scale);
if(J.degree!==16||J.P.length!==17**4||A.length!==16||D.length!==16||A.some(x=>x<=0n)||D.some(x=>x<=0n))throw 'unexpected coefficient geometry';
const digest=x=>crypto.createHash('sha256').update(x).digest('hex');
const read36=s=>{let sg=s[0]==='-';if(sg)s=s.slice(1);let x=0n;for(let i=0;i<s.length;i+=6){const q=s.slice(i,i+6);x=x*36n**BigInt(q.length)+BigInt(parseInt(q,36));}return sg?-x:x;};
const positive=x=>x<0n?-x:x;
const isqrt=n=>{let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y;}};
const conv=(a,s,g)=>{
 let m=s+1,r=Array(m**4).fill(0n);
 const off=Array.from({length:16},(_,i)=> ((i>>3)&1)*m**3+((i>>2)&1)*m*m+((i>>1)&1)*m+(i&1));
 for(let i=0;i<a.length;i++)if(a[i]){
  const j=Math.floor(i/s**3)*m**3+Math.floor(i/s**2)%s*m*m+Math.floor(i/s)%s*m+i%s;
  for(let b=0;b<16;b++)r[j+off[b]]+=a[i]*g[b];
 }
 return r;
};
let den=[1n],s=1;
for(let j=0;j<18;j++){den=conv(den,s,j<11?A:D);s++;}
if(den.length!==19**4||den.some(x=>x<=0n))throw 'den compact support';
const dims=[17,17,17,17],pw=[81n,18n,1n];
let num=J.P.map(x=>positive(read36(x)));
for(let t=0;t<4;t++){
 const st0=dims.slice(t+1).reduce((a,b)=>a*b,1),big=st0*dims[t],outer=num.length/big;
 const to=Array(outer*(big+2*st0)).fill(0n);
 for(let o=0;o<outer;o++)for(let j=0;j<big;j++)if(num[o*big+j])
  for(let k=0;k<3;k++)to[o*(big+2*st0)+j+k*st0]+=num[o*big+j]*pw[k];
 dims[t]+=2;num=to;
}
if(num.length!==den.length)throw 'degree-elevated support mismatch';
let idx=0;
for(let i=1;i<num.length;i++)if(num[i]*den[idx]>num[idx]*den[i])idx=i;
let astar=A[0];
for(let i=1;i<16;i++){const k=i.toString(2).replaceAll('0','').length,v=A[i]*9n**BigInt(k);if(v<astar)astar=v;}
const floor=isqrt(astar),C0=[num[idx],den[idx]*scl*9n**8n*floor];
if(!(floor*floor<=astar&&(floor+1n)*(floor+1n)>astar))throw 'sqrt floor';
const out={kind:'definite-newton-envelope',k:J.k,inputSHA:digest(raw),pairedIndex:idx,coeffNum:String(num[idx]),coeffDen:String(den[idx]),aStar:String(astar),sqrtLower:String(floor),C:C0.map(String)};
const q=JSON.stringify(out);fs.writeFileSync(f+'.envelope.partial',q);fs.renameSync(f+'.envelope.partial',f+'.envelope.json');console.log(q);

