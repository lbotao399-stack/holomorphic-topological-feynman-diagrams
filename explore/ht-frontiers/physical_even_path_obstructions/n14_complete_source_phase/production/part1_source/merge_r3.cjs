#!/usr/bin/env node
'use strict';
const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto');
const [mode,dir,baseline,kk,producer]=process.argv.slice(2);
const sha=x=>crypto.createHash('sha256').update(x).digest('hex');
if(!['selftest','merge'].includes(mode)||!dir||!baseline)throw 'usage: merge_r2.cjs selftest|merge DIRECTORY BASELINE_COMPACT [k PRODUCER_SHA]';
const k=Number(kk??'2');
if(!Number.isInteger(k)||k<0||k>3)throw 'channel';
const S=10,N=S**4,M=17,FINAL=M**4,unit=10n**28n,scale=64n*3n**BigInt(7-k);
const fact=Array.from({length:12},(_,j)=>Array.from({length:j},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b,1n));
const ex=(a,b)=>{if(a%b)throw 'non-exact integer interpolation';return a/b};
const comb=(n,j)=>fact[n]/(fact[j]*fact[n-j]);
function beta(n){let v=fact[n]*2n**BigInt(n);for(let j=0;j<=5-n;j++)v*=BigInt(9+2*j);return v;}
const pc=i=>{let z=0;while(i){z+=i&1;i>>=1;}return z;};
const raw=fs.readFileSync(baseline);
if(sha(raw)!=='a5580eacd5f69c5252fc8b561deb796687f25faa45dae49cfa0eee469bc2abb0')throw 'old controls SHA';
const old=JSON.parse(raw),A=old.A0.map((x,i)=>ex(BigInt(x),9n**BigInt(pc(i)))),D=old.D1.map((x,i)=>ex(BigInt(x),9n**BigInt(pc(i))));
const bits=Array.from({length:16},(_,i)=>[i>>3,(i>>2)&1,(i>>1)&1,i&1]);
const nx=i=>[1000,100,10,1].map(j=>Math.floor(i/j)%10);
const val=(v,x)=>v.reduce((s,y,i)=>s+y*bits[i].reduce((z,e,j)=>z*(e?BigInt(x[j]):1n),1n),0n);
const from36=s=>{
 if(!/^[-]?[0-9a-z]+$/.test(s))throw 'base36';
 const neg=s[0]==='-';if(neg)s=s.slice(1);
 let n=0n;for(let i=0;i<s.length;i+=6){const t=s.slice(i,i+6);n=n*36n**BigInt(t.length)+BigInt(parseInt(t,36));}
 return neg?-n:n;
};
function mkInterpolation(){
 const T=Array.from({length:S},()=>Array(S).fill(0n)),den=fact[S-1];let B=[1n];
 for(let l=0;l<S;l++){
  for(let i=0;i<=l;i++){
   const v=ex(den,fact[l])*comb(l,i)*( (l-i)%2 ? -1n : 1n);
   for(let j=0;j<B.length;j++)T[j][i]+=B[j]*v;
  }
  const C=Array(l+2).fill(0n);for(let j=0;j<B.length;j++){C[j]-=BigInt(l)*B[j];C[j+1]+=B[j];}B=C;
 }
 for(let p=0;p<S;p++)for(let j=0;j<S;j++){
  if(T[j].reduce((a,b,x)=>a+b*BigInt(x)**BigInt(p),0n)!==(j===p?den:0n))throw 'not interpolation';
 }
 return [T,den];
}
const [T,den]=mkInterpolation();
function monomials(arr){
 for(let axis=0;axis<4;axis++){
  const stride=S**(3-axis);
  for(let b=0;b<N;b++)if(Math.floor(b/stride)%S===0){
   const q=Array.from({length:S},(_,i)=>arr[b+i*stride]);
   for(let j=0;j<S;j++)arr[b+j*stride]=ex(T[j].reduce((a,v,i)=>a+v*q[i],0n),den);
  }
 }
 return arr;
}
function codi(i,side,dst){return Math.floor(i/side**3)*dst**3+(Math.floor(i/side**2)%side)*dst**2+(Math.floor(i/side)%side)*dst+(i%side);}
function geom(n){
 let out=[1n];
 for(let j=0;j<7;j++){
  const s=j+1,m=j+2,K=j<n+1?A:D,next=Array(m**4).fill(0n),O=bits.map(q=>q.reduce((z,b)=>z*m+b,0));
  for(let x=0;x<out.length;x++)if(out[x]){
   const ix=codi(x,s,m);for(let q=0;q<16;q++)next[ix+O[q]]+=out[x]*K[q];
  }
  out=next;
 }
 return out;
}
const bit=x=>x===0n?0:(x<0n?-x:x).toString(2).length;
function product(out,F,G){
 const W=Math.ceil((F.reduce((a,x)=>Math.max(a,bit(x)),0)+bit(G.reduce((a,x)=>a+x,0n))+1)/4);
 function enc(a,sgn,side){
  const n=codi(a.length-1,side,M)+1,v=Array(n).fill('0'.repeat(W));
  for(let i=0;i<a.length;i++)if(sgn*a[i]>0n)v[n-1-codi(i,side,M)]=(sgn*a[i]).toString(16).padStart(W,'0');
  return BigInt('0x'+v.join(''));
 }
 const g=enc(G,1n,8),up=(g*enc(F,1n,S)).toString(16).padStart(FINAL*W,'0'),down=(g*enc(F,-1n,S)).toString(16).padStart(FINAL*W,'0');
 if(up.length!==FINAL*W||down.length!==FINAL*W)throw 'positive Kronecker carry';
 for(let i=0;i<FINAL;i++){const j=(FINAL-1-i)*W;out[i]+=BigInt('0x'+up.slice(j,j+W))-BigInt('0x'+down.slice(j,j+W));}
}
function evalP(c,x,n=M){
 let P=c;
 for(const v of [...x].reverse()){
   const T=Array(P.length/n);
   for(let i=0;i<T.length;i++){let s=0n;for(let j=n-1;j>=0;j--)s=s*v+P[i*n+j];T[i]=s;}
   P=T;
 }
 return P[0];
}
const tabs=Array.from({length:7},()=>Array(N));
const arrivals=new Uint8Array(N),tiles=[];
function synth(n,x){
 const [a,b,c,d]=x;return (BigInt(1+n)-a**9n)*(1n+b**BigInt(n))*(2n-c**BigInt(n+2))*(d**BigInt(n+1)-3n);
}
if(mode==='selftest'){
 for(let i=0;i<N;i++)for(let n=0;n<7;n++)tabs[n][i]=-unit*beta(n)*synth(n,nx(i).map(BigInt));
}else{
 if(!/^[0-9a-f]{64}$/.test(producer??''))throw 'source candidate SHA required';
 for(let start=0;start<N;start+=16){
  const count=Math.min(16,N-start),name='tile_'+String(start).padStart(4,'0')+'.jsonl';
  const r=fs.readFileSync(path.join(dir,name)),s=r.toString('utf8');
  if(!s.endsWith('\n'))throw 'incomplete closed tile';
  const [H,...R]=s.trimEnd().split('\n').map(JSON.parse);
  if(H.kind!=='r3-pure-xi-four-channel'||H.firstIndex!==start||H.count!==count||H.side!==S||
     H.sourcePowers.join(',')!=='0,1,2,3'||H.rawDegreeB!==6||H.producerSHA!==producer||R.length!==count)throw ['tile header mismatch',name];
  R.forEach((r,offset)=>{
   const j=start+offset,x=nx(j);
   if(j!==r.index||r.X.join(',')!==x.join(',')||arrivals[j]||r.q.length!==4||r.q.some(row=>row.length!==7))throw ['invalid old node',name,j];
   if(BigInt(r.a)!==val(A,x)||BigInt(r.d)!==val(D,x))throw ['wrong old determinant',name,j];
   arrivals[j]=1;
   for(let n=0;n<7;n++)tabs[n][j]=-unit*beta(n)*from36(r.q[k][n]);
  });
  tiles.push([name,sha(r)]);
 }
 if(arrivals.some(x=>!x))throw 'incomplete grid';
}
const final=Array(FINAL).fill(0n);
const probes=[[0,0,0,0],[1,1,1,1],[3,8,2,7],[8,8,8,8]];
const checks=probes.map(x=>{
 const i=x.reduce((j,b)=>j*S+b,0),a=val(A,x),d=val(D,x);
 return tabs.reduce((z,row,n)=>z+row[i]*a**BigInt(n+1)*d**BigInt(6-n),0n);
});
for(let n=0;n<7;n++){product(final,monomials(tabs[n]),geom(n));tabs[n]=null;}
for(let i=0;i<probes.length;i++)if(evalP(final,probes[i].map(BigInt))!==checks[i])throw 'raw anchor equality';
if(mode==='selftest'){
 for(const x of [[9n,2n,4n,5n],[11n,12n,13n,14n],[2n,0n,8n,17n]]){
  const a=val(A,x),d=val(D,x);
  const truth=Array.from({length:7},(_,n)=>-unit*beta(n)*synth(n,x)*a**BigInt(n+1)*d**BigInt(6-n)).reduce((a,b)=>a+b,0n);
  if(evalP(final,x)!==truth)throw 'synthetic polynomial off-grid check';
 }
 console.log('Exact degree-9→16 interpolation and determinant convolution synthetic test PASS');
}else{
 const record={kind:'r3-pure-integrated-source',k:'R3C'+k,degree:16,scale:String(scale),
  determinantRawA:A.map(String),determinantRawD:D.map(String),P:final.map(x=>x.toString(36)),producer,
  denominator:'a^(23/2)d^7',definition:'10^28 * 3^(-7) * [z^k] Q(3,3z,0)',probes};
 const name=path.join(dir,'newtonR3C'+k+'.json'),ss=JSON.stringify(record),f=name+'.stage.'+process.pid;
 const fd=fs.openSync(f,'wx');fs.writeSync(fd,ss);fs.fsyncSync(fd);fs.closeSync(fd);fs.renameSync(f,name);
 const base=path.join(dir,'tiles.sha256');
 const m=tiles.map(([n,h])=>h+'  '+n).join('\n')+'\n';
 if(fs.existsSync(base)&&fs.readFileSync(base,'utf8')!==m)throw 'tile manifest mismatch';
 if(!fs.existsSync(base)){fs.writeFileSync(base+'.stage',m);fs.renameSync(base+'.stage',base);}
 console.log(JSON.stringify({k,sha:sha(ss),size:Buffer.byteLength(ss),file:name}));
}
