#!/usr/bin/env node
'use strict';
const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto');
const [mode,dir,baseline,kk,outdir]=process.argv.slice(2);
const producer='2d49519886a3d78802c645054737d515e81d70f4abcaa8cf580f13d1563e587a';
const sha=x=>crypto.createHash('sha256').update(x).digest('hex');
if(!['selftest','plan','merge'].includes(mode)||!dir||!baseline)throw 'usage: merge_r4.cjs selftest|plan|merge RAW_DIR BASELINE_COMPACT [k OUTPUT_DIR]';
const k=Number(kk??'2');
if(!Number.isInteger(k)||k<0||k>2)throw 'channel';
const S=11,N=S**4,M=17,FINAL=M**4,unit=10n**28n,scale=64n*4n**BigInt(7-k);
const fact=Array.from({length:12},(_,j)=>Array.from({length:j},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b,1n));
const ex=(a,b)=>{if(a%b)throw 'non-exact integer interpolation';return a/b};
const comb=(n,j)=>fact[n]/(fact[j]*fact[n-j]);
function beta(n){let v=fact[n]*2n**BigInt(n);for(let j=0;j<=5-n;j++)v*=BigInt(11+2*j);return v;}
const pc=i=>{let z=0;while(i){z+=i&1;i>>=1;}return z;};
const raw=fs.readFileSync(baseline);
if(sha(raw)!=='a5580eacd5f69c5252fc8b561deb796687f25faa45dae49cfa0eee469bc2abb0')throw 'old controls SHA';
const old=JSON.parse(raw),A=old.A0.map((x,i)=>ex(BigInt(x),9n**BigInt(pc(i)))),D=old.D1.map((x,i)=>ex(BigInt(x),9n**BigInt(pc(i))));
if(A.some(x=>x<0n)||D.some(x=>x<0n))throw Error("non-positive coefficient in Gram determinants");
const bits=Array.from({length:16},(_,i)=>[i>>3,(i>>2)&1,(i>>1)&1,i&1]);
const nx=i=>[1331,121,11,1].map(j=>Math.floor(i/j)%11);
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
 for(let j=0;j<6;j++){
  const s=j+1,m=j+2,K=j<n?A:D,next=Array(m**4).fill(0n),O=bits.map(q=>q.reduce((z,b)=>z*m+b,0));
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
 const g=enc(G,1n,7),up=(g*enc(F,1n,S)).toString(16).padStart(FINAL*W,'0'),down=(g*enc(F,-1n,S)).toString(16).padStart(FINAL*W,'0');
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
 const [a,b,c,d]=x;return (BigInt(1+n)-a**10n)*(1n+b**BigInt(n))*(2n-c**BigInt(n+2))*(d**BigInt(n+1)-3n);
}
if(mode==='selftest'){
 for(let i=0;i<N;i++)for(let n=0;n<7;n++)tabs[n][i]=-unit*beta(n)*synth(n,nx(i).map(BigInt));
}else{
 const names=Array.from({length:Math.ceil(N/16)},(_,i)=>'tile_'+String(16*i).padStart(5,'0'));
 const expectedFiles=names.flatMap(x=>[x+'.jsonl',x+'.sha256']).sort();
 const seen=fs.readdirSync(dir).filter(x=>x.startsWith('tile_')).sort();
 if(JSON.stringify(seen)!==JSON.stringify(expectedFiles))throw Error('missing or extraneous tile/seal/stage');
 const manifest=fs.readFileSync(path.join(dir,'tiles.sha256'),'utf8');
 const seal=names.map(x=>{
   const v=fs.readFileSync(path.join(dir,x+'.sha256'),'utf8');
   if(!/^[0-9a-f]{64}\n$/.test(v))throw Error('noncanonical seal');
   return v.trim();
 });
 if(manifest!==names.map((x,i)=>seal[i]+'  '+x+'.jsonl\n').join(''))throw Error('tile manifest vs seal mismatch');
 function canon(x){
   if(Array.isArray(x))return '['+x.map(canon).join(',')+']';
   if(x!==null&&typeof x==='object')return '{'+Object.keys(x).sort().map(k=>JSON.stringify(k)+':'+canon(x[k])).join(',')+'}';
   return JSON.stringify(x);
 }
 for(let t=0;t<names.length;t++){
  const start=16*t,count=Math.min(16,N-start),name=names[t]+'.jsonl';
  const r=fs.readFileSync(path.join(dir,name)),s=r.toString('utf8');
  if(sha(r)!==seal[t]||!s.endsWith('\n'))throw Error('bad closed tile seal or final newline '+name);
  const cells=s.slice(0,-1).split('\n');
  const H={kind:'r4-proof-grid-v1',start,count,side:S,degreeB:6,sourcePowers:[0,1,2],workerSHA:producer};
  if(cells[0]!==canon(H)||cells.length!==count+1)throw Error('tile metadata mismatch '+name);
  cells.slice(1).forEach((line,offset)=>{
    const packet=JSON.parse(line),r=packet.row;
    if(line!==canon({row:r,sha:sha(canon(r)+'\n')}))throw Error('bad row seal '+name);
    const j=start+offset,x=nx(j);
    if(Object.keys(r).sort().join(',')!=='X,a,d,index,q'||j!==r.index||JSON.stringify(r.X)!==JSON.stringify(x.map(String))||
       arrivals[j]||r.q.length!==3||r.q.some(row=>row.length!==7||row.some(c=>typeof c!=='string'||!(/^(0|-?[1-9a-z][0-9a-z]*)$/).test(c))))throw Error('bad old node '+j);
    if(!/^[1-9][0-9]*$/.test(r.a)||!/^[1-9][0-9]*$/.test(r.d)||BigInt(r.a)!==val(A,x)||BigInt(r.d)!==val(D,x))throw Error('wrong old determinant '+j);
    arrivals[j]=1;
    if(mode==='merge')for(let n=0;n<7;n++)tabs[n][j]=-unit*beta(n)*from36(r.q[k][n]);
  });
  tiles.push([name,seal[t]]);
 }
 if(mode==='plan'){
  if(arrivals.some(x=>!x))throw Error('missing rows');
  console.log(JSON.stringify({kind:'r4-readonly-preflight',rows:N,tiles:names.length,rawManifestSHA:sha(manifest),workerSHA:producer,sourcePowers:[0,1,2]})); return;
 }
 if(arrivals.some(x=>!x))throw 'incomplete grid';
}
const final=Array(FINAL).fill(0n);
const probes=[[0,0,0,0],[1,1,1,1],[3,8,2,7],[8,8,8,8]];
const checks=probes.map(x=>{
 const i=x.reduce((j,b)=>j*S+b,0),a=val(A,x),d=val(D,x);
 return tabs.reduce((z,row,n)=>z+row[i]*a**BigInt(n)*d**BigInt(6-n),0n);
});
for(let n=0;n<7;n++){product(final,monomials(tabs[n]),geom(n));tabs[n]=null;}
for(let i=0;i<probes.length;i++)if(evalP(final,probes[i].map(BigInt))!==checks[i])throw 'raw anchor equality';
if(mode==='selftest'){
 for(const x of [[9n,2n,4n,5n],[11n,12n,13n,14n],[2n,0n,8n,17n]]){
  const a=val(A,x),d=val(D,x);
  const truth=Array.from({length:7},(_,n)=>-unit*beta(n)*synth(n,x)*a**BigInt(n)*d**BigInt(6-n)).reduce((a,b)=>a+b,0n);
  if(evalP(final,x)!==truth)throw 'synthetic polynomial off-grid check';
 }
 console.log('Exact degree-10→16 interpolation and determinant convolution synthetic test PASS');
}else{
 const record={kind:'r4-pure-integrated-source',k:'R4C'+k,degree:16,scale:String(scale),
  determinantRawA:A.map(String),determinantRawD:D.map(String),P:final.map(x=>x.toString(36)),producer,
  denominator:'a^(23/2)d^7',definition:'10^28 * 4^(-7) * [z^k] Q(4,4z,0)',probes};
 if(!outdir||fs.realpathSync(outdir)===fs.realpathSync(dir))throw Error('distinct pre-created output dir required');
 record.rawManifestSHA=sha(fs.readFileSync(path.join(dir,'tiles.sha256')));
 const name=path.join(outdir,'newtonR4C'+k+'.json'),ss=JSON.stringify(record),f=name+'.stage.'+process.pid;
 const fd=fs.openSync(f,'wx');fs.writeFileSync(fd,ss);fs.fsyncSync(fd);fs.closeSync(fd);
 if(fs.existsSync(name)){
   if(!fs.readFileSync(name).equals(Buffer.from(ss)))throw Error('previous merged output is immutable');
   fs.unlinkSync(f);
 }else{fs.linkSync(f,name);fs.unlinkSync(f);}
 const d=fs.openSync(outdir,'r');fs.fsyncSync(d);fs.closeSync(d);
 console.log(JSON.stringify({k,sha:sha(ss),size:Buffer.byteLength(ss),file:name}));
}
