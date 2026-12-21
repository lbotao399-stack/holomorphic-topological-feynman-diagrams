'use strict';
// Direct local fixed-width labeled-multiplicity compact evaluator. No source tensors are read.
const fs=require('node:fs'),Path=require('node:path'),crypto=require('node:crypto'),Module=require('node:module');
const [candidate,prime,idx]=process.argv.slice(2);
if(!['1000003','1000033'].includes(prime)||!['0','1'].includes(idx))throw Error('prime/fixture');
const pinned='eab0ddc95b6295c4ed46926f1d905bf153c0d9fad8ceac42cf28852db08fae2e';
const raw=fs.readFileSync(candidate);
if(crypto.createHash('sha256').update(raw).digest('hex')!==pinned)throw Error('wrong candidate');
process.env.EVEN_PROBE_PRIME=prime;
const src=raw.toString().split('\n').slice(1).join('\n');
const local=`
module.exports.r5Point=function(x) {
 const o=oldMod(x), {a,d,J,V}=o;
 if(!a||!d||!J)throw Error('bad Gram reduction');
 if (2*(P-1)*(P-1)>=Number.MAX_SAFE_INTEGER)throw Error('nonexact modular arithmetic');
 function sample(s,r){
  const t=mod(s*inv(J)),q=mod(1-s),n=2*r;
  if(!t||!q)throw Error('bad compact node');
  const h=V[E], M=V.map((row,i)=>row.map((v,j)=>mod(v-mod(t*h[i])*h[j])));
  const mix=h.map((v,i)=>i===E?q:mod(-t*v));
  const u=h.map((v,i)=>i===E?mod(q*J):mod(flow[i]+q*v));
  const newOnly=Array(n+1).fill(0);newOnly[0]=1;
  for(let j=2;j<=n;j+=2)newOnly[j]=mod(mod((j-1)*(-t))*newOnly[j-2]);
  const H=Array.from({length:n+1},()=>new Int32Array(65536).fill(-1));
  function sumP(mask,m){
   if(mask===0)return newOnly[m];
   if((pop[mask]+m)&1)return 0;
   let z=H[m][mask];if(z>=0)return z;
   const bit=mask&-mask,i=31-Math.clz32(bit),R=mask^bit;
   z=m?mod(mod(m*mix[i])*sumP(R,m-1)):0;
   for(let B=R;B;B&=B-1){
    const e=B&-B,j=31-Math.clz32(e);
    z=mod(z+M[i][j]*sumP(R^e,m));
   }
   H[m][mask]=z;return z;
  }
  let c0=0,c1=0;
  for(const [source,_,sg,mask] of minors){
   const b=mod(sg*sumP(mask,n));if(!b)continue;
   let z0=1,z1=0;
   for(const i of source){z1=mod(z1*u[i]+z0*mix[i]);z0=mod(z0*u[i]);}
   c0=mod(c0+b*z0);c1=mod(c1+b*z1);
  }
  let den=mod((r%2?-1:1)*q*pow(t,r));
  for(let j=1;j<2*r;j+=2)den=mod(den*j);
  return [mod(c0*inv(den)),mod(c1*inv(den))];
 }
 function exactCompact(r){
  const nodes=Array.from({length:7},(_,j)=>mod((j+1)*inv(8)));
  const ys=nodes.map(s=>sample(s,r));
  const B=[0,1].map(k=>polyInterp(nodes,ys.map(u=>u[k])));
  for(const s of [mod(2*inv(11)),mod(3*inv(11))]){
   const f=sample(s,r);
   if(B.some((u,k)=>qeval(s,u)!==f[k]))throw Error('local compact degree/holdout');
  }
  return B.map(A=>mod(-inv(d)*A.reduce((z,b,j)=>{
   let f=fact[j];for(let k=j+1;k<7;k++)f=mod(f*mod(r+mod((2*k+3)*inv2)));
   return mod(z+b*f);
  },0)));
 }
 const rows=Array.from({length:7},(_,j)=>exactCompact(j+1));
 const q4=polyInterp([1,2,3,4,5,6,7],rows.map(z=>z[1]))[4];
 const unit=pow(10,28), c0=mod(mod(unit*rows[4][0])*inv(pow(5,7)));
 const T1=mod(unit*q4);
 const intercept=mod(c0+mod(4824*inv(15625))*T1);
 return {a,d,c0,T1,intercept};
};
`;
const m=new Module(Path.resolve(candidate),module);m._compile(src+local,Path.resolve(candidate));
const X=idx==='0'?[11n,4n,13n,6n]:[3n,12n,5n,17n];
console.log(JSON.stringify({candidateSHA:pinned,prime:Number(prime),fixture:Number(idx),X:X.map(Number),...m.exports.r5Point(X)}));
