#!/usr/bin/env node
'use strict';
const fs=require('node:fs'),vm=require('node:vm'),path=require('node:path'),crypto=require('node:crypto');
const [producer,dir]=process.argv.slice(2);
if(!dir)throw 'usage: node heldout_r3.cjs CANDIDATE_JS GRID_DIRECTORY';
const raw=fs.readFileSync(producer),tag=crypto.createHash('sha256').update(raw).digest('hex');
const core=raw.toString().split(/^const fs2=require/m)[0],ctx={require,process,console};
vm.runInNewContext(core+'\n;globalThis.kernel={rawPurePoly,deleteData,oldMod,compactUnpaired,P};',ctx);
const {rawPurePoly,deleteData,oldMod,compactUnpaired,P}=ctx.kernel,p=BigInt(P);
const mod=x=>{const y=x%p;return y<0n?y+p:y;};
function from36(s){const neg=s[0]==='-';if(neg)s=s.slice(1);let v=0n;for(let i=0;i<s.length;i+=6){const t=s.slice(i,i+6);v=v*36n**BigInt(t.length)+BigInt(parseInt(t,36));}return neg?-v:v;}
function evalP(v,x){for(const a of [...x].reverse()){const A=Array(v.length/17);for(let i=0;i<A.length;i++){let t=0n;for(let j=16;j>=0;j--)t=t*a+v[17*i+j];A[i]=t;}v=A;}return v[0];}
function beta(n){let t=2n**BigInt(n);for(let j=2;j<=n;j++)t*=BigInt(j);for(let j=0;j<=5-n;j++)t*=BigInt(9+2*j);return t;}
const test=[[10n,2n,3n,1n],[11n,12n,13n,14n],[161n,17n,12n,0n]];
const U=test.map(x=>{
 const {a,d}=deleteData(x), rows=rawPurePoly(x,0,4,[8n,17n]),O=oldMod(x);
 if(O.a!==Number(mod(a))||O.d!==Number(mod(d)))throw 'old independent point Gram';
 return {a,d,rows,conf:compactUnpaired(O,3)};
});
if(dir==='--probe'){
 for(let k=0;k<=3;k++)for(const {a,d,rows,conf} of U){
  const exact=-(10n**28n)*rows[k].reduce((s,t,n)=>s+t*beta(n)*a**BigInt(n+1)*d**BigInt(6-n),0n);
  if(mod(exact)!==mod(10n**28n*64n*BigInt(conf[k])*a**11n*d**7n))throw 'off-grid probe mismatch';
 }
 console.log('12 off-grid raw/compact normalization probes PASS',P);
 process.exit(0);
}
for(let k=0;k<=3;k++){
 const filename=path.join(dir,'newtonR3C'+k+'.json');
 const data=JSON.parse(fs.readFileSync(filename,'utf8')),scale=64n*3n**BigInt(7-k);
 if(data.k!=='R3C'+k||data.degree!==16||BigInt(data.scale)!==scale||data.producer!==tag||data.P.length!==17**4)throw 'tensor metadata';
 const PP=data.P.map(from36);
 for(let i=0;i<test.length;i++){
  const {a,d,rows,conf}=U[i],value=evalP(PP,test[i]);
  const exact=-(10n**28n)*rows[k].reduce((s,t,n)=>s+t*beta(n)*a**BigInt(n+1)*d**BigInt(6-n),0n);
  if(value!==exact)throw ['off-lattice exact aligned coefficient mismatch',k,i];
  if(mod(value*3n**BigInt(7-k))!==mod(10n**28n*BigInt(conf[k])*scale*a**11n*d**7n))throw ['ungrouped compact normalization mismatch',k,i];
 }
 console.log(JSON.stringify({kind:'off-grid-passed',channel:k,prime:P,rawPoints:test.map(x=>x.map(String))}));
}
