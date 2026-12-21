#!/usr/bin/env node
const fs=require('node:fs'),hash=require('node:crypto').createHash;
const raw=fs.readFileSync(process.argv[2]??'compact_controls.json');
if(hash('sha256').update(raw).digest('hex')!=='a5580eacd5f69c5252fc8b561deb796687f25faa45dae49cfa0eee469bc2abb0')throw 'compact hash';
const Q=JSON.parse(raw);
function from36(s){let q=0n,k=s[0]==='-'?1:0;for(let j=k;j<s.length;j++)q=36n*q+BigInt(parseInt(s[j],36));return k?-q:q}
const P=Q.P.map(from36),A=Q.A0.map(BigInt),D=Q.D1.map(BigInt);
const choose=(n,k)=>{let v=1n;for(let j=1;j<=k;j++)v=v*BigInt(n+1-j)/BigInt(j);return v};
const digits=(x,n)=>[Math.floor(x/n**3),Math.floor(x/n**2)%n,Math.floor(x/n)%n,x%n];
const idx=(x,n)=>x.reduce((s,v)=>s*n+v,0);
let M=Array(65536).fill(0n);
for(let q=0;q<P.length;q++){
 const I=digits(q,14),p=(P[q]<0n?-P[q]:P[q])*I.reduce((m,i)=>m*choose(13,i),1n);
 M[idx(I,16)]=p;
}
for(const s of [1,16,256,4096]){
 const N=Array(65536).fill(0n);
 for(let i=0;i<M.length;i++)if(M[i]){N[i]+=M[i];N[i+s]+=2n*M[i];N[i+2*s]+=M[i];}
 M=N;
}
let H=Array(65536).fill(0n);H[0]=1n;
const S=Array.from({length:16},(_,i)=>idx(digits(i,2),16));
for(let p=0;p<15;p++){
 const N=Array(65536).fill(0n),q=p<8?A:D;
 for(let i=0;i<H.length;i++)if(H[i])for(let j=0;j<16;j++)N[i+S[j]]+=H[i]*q[j];
 H=N;
}
let u=0n,v=1n,at=-1;
for(let i=0;i<H.length;i++){
 if(H[i]<=0n)throw 'nonpositive denominator control';
 if(M[i]*v>u*H[i]){u=M[i];v=H[i];at=i;}
}
const d=v*BigInt(Q.scale),a=BigInt(Q.a0);
if(String(u)!=='9710811563885472728903949291705931397135700686458606896642453552026982558360567306272230327055414423654017013742870243395053476422078128892169291769849504216221360330957202702346106332224919384655543175835750390529037150920990544992653033784685363200000'||String(d)!=='5264569450249300354134419666582467834041204134349984813194475860934163983291772880923859506467558779132565825040125344941827770693201634859747638295873501081114834788971836141043785052122525635385184458462025925257673466652805962326480664760680448000000'||at!==65535)throw 'unexpected coefficient maximum';
if(!(u*u*10n**22n < 2374n**2n*d*d*a))throw 'strict envelope fails';
console.log('PAIRED ENVELOPE PASS: raw bound C=2374/10^11; max at',digits(at,16));
