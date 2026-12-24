#!/usr/bin/env node
const fs=require('node:fs'),path=require('node:path'),zlib=require('node:zlib'),crypto=require('node:crypto');
const dir=process.argv[2]??'.';
const source=l=>{
 const f=zlib.gunzipSync(fs.readFileSync(path.join(dir,'source_compact_'+l+'.json.gz'))),
 q=JSON.parse(f);
 if(q.sourcePower!==l||q.sourceReference!==1000)throw 'source power input';
 return [q,crypto.createHash('sha256').update(f).digest('hex')];
};
function from36(s){let q=0n,k=s[0]==='-'?1:0;for(let j=k;j<s.length;j++)q=36n*q+BigInt(parseInt(s[j],36));return k?-q:q}
function isqrt(x){if(!x)return 0n;let p=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let y=(p+x/p)>>1n;if(y>=p)return p;p=y;}}
const choose=(n,k)=>{let v=1n;for(let j=1;j<=k;j++)v=v*BigInt(n+1-j)/BigInt(j);return v};
const digits=(x,n)=>[Math.floor(x/n**3),Math.floor(x/n**2)%n,Math.floor(x/n)%n,x%n];
const idx=(x,n)=>x.reduce((s,v)=>s*n+v,0);
const Q=source(0)[0],A=Q.A0.map(BigInt),D=Q.D1.map(BigInt);
let H=Array(65536).fill(0n);H[0]=1n;
const S=Array.from({length:16},(_,i)=>idx(digits(i,2),16));
for(let p=0;p<15;p++){
 const N=Array(65536).fill(0n),q=p<8?A:D;
 for(let i=0;i<H.length;i++)if(H[i])for(let j=0;j<16;j++)N[i+S[j]]+=H[i]*q[j];
 H=N;
}
if(H.some(v=>v<=0n))throw 'nonpositive denominator coefficient';
const scale=10n**48n,s0=isqrt(BigInt(Q.a0));
const elevate=Array.from({length:14**4},(_,k)=>{
 const j=digits(k,14);
 return [idx(j,16),j.reduce((s,d)=>s*choose(13,d),1n)];
});
function envelope(q){
 const P=q.P.map(from36);
 let M=Array(65536).fill(0n);
 for(const [i,p] of P.entries())M[elevate[i][0]]=(p<0n?-p:p)*elevate[i][1];
 for(const s of [1,16,256,4096]){
  const N=Array(65536).fill(0n);
  for(let i=0;i<M.length;i++)if(M[i]){N[i]+=M[i];N[i+s]+=2n*M[i];N[i+2*s]+=M[i];}
  M=N;
 }
 let u=0n,v=1n,at=-1;
 for(let i=0;i<H.length;i++)if(M[i]*v>u*H[i]){u=M[i];v=H[i];at=i;}
 const den=v*BigInt(Q.scale)*s0;
 return {upper:[String((u*scale+den-1n)/den),String(scale)],exact:[String(u),String(den)],maxIndex:at<0?null:digits(at,16)};
}
const out=[];
for(let l=0;l<1;l++){
 const [q,sha]=source(l);
 if(q.scale!==Q.scale||q.a0!==Q.a0||q.d0!==Q.d0||q.A0.join()!=Q.A0.join()||q.D1.join()!=Q.D1.join())throw 'source determinant mismatch';
 const ans={l,sha,...envelope(q)};
 out.push(ans);
 console.log('SOURCE ENVELOPE',l,ans.upper,ans.maxIndex);
}
fs.writeFileSync(path.join(dir,'source_envelopes.json'),JSON.stringify(out));

