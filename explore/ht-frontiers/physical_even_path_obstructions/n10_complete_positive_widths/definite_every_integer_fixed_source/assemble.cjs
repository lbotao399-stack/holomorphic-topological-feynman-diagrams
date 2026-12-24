#!/usr/bin/env node
/* Assemble ONE exact definite Newton numerator from both completed 11^4 shards.
   Usage: node assemble.cjs k DIRECTORY [GRAPH_COMPACT_CONTROL_JSON]
   No quadrature or modulo inference here. */
'use strict';
const fs=require('node:fs'),readline=require('node:readline'),crypto=require('node:crypto'),path=require('node:path');
const k=Number(process.argv[2]),dir=process.argv[3],oldfile=process.argv[4]||path.join(__dirname,'work','baseline_compact_controls.json');
if(!Number.isInteger(k)||k<0||k>7||!dir)throw 'Newton k in 0..7 and grid directory required';
const ex=(a,b)=>{const q=a/b;if(q*b!==a)throw ['not exact',String(b)];return q};
const fact=Array.from({length:20},(_,n)=>Array.from({length:n},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b,1n));
const comb=(n,j)=>fact[n]/(fact[n-j]*fact[j]);
const signedNewton=(j)=>((k-j)%2?-1n:1n)*comb(k,j);
const betaInt=(r,n)=>{
 let t=2n**BigInt(n)*fact[n];for(let j=0;j<=5-n;j++)t*=BigInt(2*r+3+2*j);return t;
};
const scale=232243200n; // 64*9!, Q_r already cleared.
const S=11, N=S**4, M=17, FINAL=M**4;
const tab=Array.from({length:7},()=>new Array(N)),marks=new Uint8Array(N);
const digest=buf=>crypto.createHash('sha256').update(buf).digest('hex');
const oldRaw=fs.readFileSync(oldfile);
if(digest(oldRaw)!=='a5580eacd5f69c5252fc8b561deb796687f25faa45dae49cfa0eee469bc2abb0')throw 'old normalization tensor SHA';
const old=JSON.parse(oldRaw),distance=i=>{let z=0;while(i){z+=i&1;i>>=1;}return z;};
const A=old.A0.map((x,i)=>ex(BigInt(x),9n**BigInt(distance(i)))), D=old.D1.map((x,i)=>ex(BigInt(x),9n**BigInt(distance(i))));
const nx=i=>[1331,121,11,1].map(j=>Math.floor(i/j)%11);
function oldEval(f,t){
 let v=0n;for(let i=0;i<16;i++){let c=f[i];for(let j=0;j<4;j++)if(i&(1<<(3-j)))c*=BigInt(t[j]);v+=c;}return v;
}
let gridSHA=null;
async function load(sh){
 let header=false,next=sh;
 const rr=readline.createInterface({input:fs.createReadStream(path.join(dir,'shard'+sh+'.jsonl')),crlfDelay:Infinity});
 for await(const ln of rr){
  const row=JSON.parse(ln);
  if(!header){
    if(row.kind!=='header'||row.shard!==sh||row.count!==2||row.N!==N||row.side!==S||row.cubeScale!=='3628800'||row.sourceXi!==1000||row.g0!==1)throw 'header mismatch';
    if(gridSHA&&row.sourceSHA!==gridSHA)throw 'grid producer hash mismatch';gridSHA=row.sourceSHA;
    header=true;continue;
  }
  const j=row.index,x=nx(j);
  if(j!==next||marks[j]||x.join(',')!==row.old.join(',')||row.qRScaledByCube.length!==8)throw ['invalid row index',j,next];
  marks[j]=1;next+=2;
  const a=BigInt(row.a),d=BigInt(row.d);if(a!==oldEval(A,x)||d!==oldEval(D,x))throw ['old grid a,d mismatch',j];
  const pref=Array.from({length:k+1},(_,r)=>signedNewton(r)*a**BigInt(4-Math.min(r+1,4)));
  for(let n=0;n<7;n++){
   let y=0n;for(let r=0;r<=k;r++)y+=pref[r]*betaInt(r+1,n)*BigInt(row.qRScaledByCube[r][n]);
   tab[n][j]=y;
  }
 }
 if(!header||next<N)throw ['incomplete physical old shard',sh,next];
}
function matInterp(){
 const T=Array.from({length:S},()=>Array(S).fill(0n)),den=fact[10];
 let B=[1n];
 for(let l=0;l<S;l++){
  const r=den/fact[l];
  for(let i=0;i<=l;i++){
   const st=(l-i)%2?-1n:1n,f=r*st*comb(l,i);
   for(let j=0;j<B.length;j++)T[j][i]+=B[j]*f;
  }
  const c=Array(B.length+1).fill(0n);for(let j=0;j<B.length;j++){c[j]-=BigInt(l)*B[j];c[j+1]+=B[j];}B=c;
 }
 for(let p=0;p<S;p++)for(let j=0;j<S;j++){
  let x=0n;for(let i=0;i<S;i++)x+=T[j][i]*BigInt(i)**BigInt(p);
  if(x!==(j===p?den:0n))throw 'integer interpolation matrix broken';
 }
 return {T,den};
}
const {T,den}=matInterp();
function monomials(arr){
 for(let a=0;a<4;a++){
  const stride=S**(3-a);
  for(let base=0;base<N;base++)if(Math.floor(base/stride)%S===0){
    const x=Array.from({length:S},(_,i)=>arr[base+i*stride]);
    for(let j=0;j<S;j++){
     let v=0n;for(let i=0;i<S;i++)v+=T[j][i]*x[i];
     arr[base+j*stride]=ex(v,den);
    }
  }
 }
 return arr;
}
const stride=[M**3,M**2,M,1];
function mapIndex(i,side){
 return Math.floor(i/(side**3))*stride[0]+Math.floor(i/(side**2))%side*stride[1]+Math.floor(i/side)%side*stride[2]+(i%side);
}
function geom(n){
 let c=[1n],s=1;
 for(let j=0;j<6;j++){c=convSmall(c,s,j<n?A:D);s++;}
 return c;
}
function convSmall(a,s,g){
 let m=s+1,r=Array(m**4).fill(0n);
 const off=Array.from({length:16},(_,i)=> ((i>>3)&1)*m**3+((i>>2)&1)*m*m+((i>>1)&1)*m+(i&1));
 for(let i=0;i<a.length;i++)if(a[i]){
  const j=Math.floor(i/s**3)*m**3+Math.floor(i/s**2)%s*m*m+Math.floor(i/s)%s*m+i%s;
  for(let b=0;b<16;b++)r[j+off[b]]+=a[i]*g[b];
 }
 return r;
}
const bit=n=>n===0n?0:(n<0n?-n:n).toString(2).length;
function encode(a,side,w,sgn){
 const sz=mapIndex(a.length-1,side)+1,pad='0'.repeat(w),out=Array(sz).fill(pad);
 for(let i=0;i<a.length;i++){let v=BigInt(sgn)*a[i];if(v>0n)out[sz-1-mapIndex(i,side)]=v.toString(16).padStart(w,'0');}
 return BigInt('0x'+out.join(''));
}
function productAdd(out,F,G){
 const bitsQ=F.reduce((a,b)=>Math.max(a,bit(b)),0),sumG=G.reduce((a,b)=>a+b,0n),w=Math.ceil((bitsQ+bit(sumG)+1)/4);
 const g=encode(G,7,w,1),p=encode(F,11,w,1),m=encode(F,11,w,-1);
 const u=(p*g).toString(16).padStart(FINAL*w,'0'),v=(m*g).toString(16).padStart(FINAL*w,'0');
 if(u.length!==FINAL*w||v.length!==FINAL*w)throw 'Kronecker carry';
 for(let i=0;i<FINAL;i++){
  const j=(FINAL-1-i)*w;out[i]+=BigInt('0x'+u.slice(j,j+w))-BigInt('0x'+v.slice(j,j+w));
 }
 return w;
}
function polyValue(P,s,x){
 let out=0n;
 for(let i=P.length-1;i>=0;i--)if(P[i]){
  let v=P[i],j=i;
  for(let d=3;d>=0;d--){v*=BigInt(x[d])**BigInt(j%s);j=Math.floor(j/s);}
  out+=v;
 }
 return out;
}
const read36=s=>{
 let neg=s[0]==='-';if(neg)s=s.slice(1);
 let v=0n;for(let j=0;j<s.length;j+=6){const t=s.slice(j,j+6);v=v*36n**BigInt(t.length)+BigInt(parseInt(t,36));}
 return neg?-v:v;
};
function coldR1(out){
 // F(1)=−Q_1 times original stripped P*, raised by old a^3.
 const factor=-scale*[5n,7n,9n,11n,13n,15n,17n].reduce((a,b)=>a*b,1n),den0=128n*BigInt(old.scale);
 let v=old.P.map((s,i)=>{
  let pref=factor,d=den0;
  for(let j=0;j<4;j++){const l=Math.floor(i/14**j)%14;pref*=comb(13,l);d*=9n**BigInt(l);}
  return ex(read36(s)*pref,d);
 }),m=14;
 for(let j=0;j<3;j++)v=convSmall(v,m++,A);
 if(v.some((x,i)=>x!==out[i]))throw 'full aligned r=1 numerator mismatch';
 return true;
}
async function main(){
 const st=Date.now();await load(0);await load(1);if(marks.some(x=>!x))throw 'grid index coverage';
 const test=[[0,0,0,0],[1,1,1,1],[3,8,2,9],[10,10,10,10]];
 const truth=test.map(x=>{let j=x[0]*1331+x[1]*121+x[2]*11+x[3],a=oldEval(A,x),d=oldEval(D,x);return tab.reduce((z,t,n)=>z+t[j]*a**BigInt(n)*d**BigInt(6-n),0n)});
 console.log(JSON.stringify({kind:'read_grid',k,gridSHA,ms:Date.now()-st}));
 const out=Array(FINAL).fill(0n),widths=[];
 for(let n=0;n<7;n++){
  monomials(tab[n]);widths.push(productAdd(out,tab[n],geom(n)));tab[n]=null;
  console.log(JSON.stringify({kind:'assembled_n',k,n,ms:Date.now()-st,width:widths.at(-1),rss:process.memoryUsage().rss}));
 }
 if(test.some((x,j)=>polyValue(out,M,x)!==truth[j]))throw 'assembled physical anchor mismatch';
 if(k===0)coldR1(out);
 const data={kind:'aligned-exact-newton',k,baseR:1,degree:16,scale:String(scale),graph:'strict-signed-single-return',fixedXi:1000,g0:1,gridSHA,determinantRawA:A.map(String),determinantRawD:D.map(String),P:out.map(v=>v.toString(36)),coeffOrder:'raw monomial lex X,Y,Z,W',denominator:'a^(23/2) d^7'};
 const json=JSON.stringify(data),f=path.join(dir,'newton'+k+'.json');fs.writeFileSync(f+'.partial',json);fs.renameSync(f+'.partial',f);
 console.log(JSON.stringify({kind:'done',k,ms:Date.now()-st,sha256:digest(json),file:f,widths}));
}
main().catch(e=>{console.error(e);process.exitCode=1;});

