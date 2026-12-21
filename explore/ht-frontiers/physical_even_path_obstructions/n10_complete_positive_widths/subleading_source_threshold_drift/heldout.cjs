const fs=require('node:fs'), vm=require('node:vm'),path=require('node:path');
const [producer,dir]=process.argv.slice(2);
let s=fs.readFileSync(producer,'utf8');
s=s.replace(/^for\(const X of A\)check\(X,powers\);[\s\S]*?(?=const fs0=)/m,'');
s=s.replace(/^if\(process\.argv\[3\]\)checkCompact[^\n]*\n/m,'');
s=s.replace(/^if\(process\.env\.DRIFT_PRODUCTION\) checkpoint[^\n]*\n/m,'');
const ctx={require,process,console};vm.runInNewContext(s+';globalThis.evalBlock=driftBuckets;globalThis.evalGram=deleteData;',ctx);
const rows=Array.from({length:7},(_,k)=>JSON.parse(fs.readFileSync(path.join(dir,'newtonB'+k+'.json'),'utf8')));
function b36(x){let n=0n,p=0;if(x[0]==='-')p=1;
 for(let i=p;i<x.length;i+=6){const z=x.slice(i,i+6);n=n*36n**BigInt(z.length)+BigInt(parseInt(z,36));}return p?-n:n;}
for(const X of [[12n,13n,15n,17n],[29n,5n,1n,20n],[1000n,1000n,1000n,1000n]]){
 const J=ctx.evalBlock(X),{a,d}=ctx.evalGram(X);
 function val(P){
  for(let j=3;j>=0;j--){const next=new Array(P.length/17);
   for(let i=0;i<next.length;i++){let t=0n;for(let k=16;k>=0;k--)t=t*X[j]+P[17*i+k];next[i]=t;}P=next;}
  return P[0];
 }
 for(let k=0;k<7;k++){
  const r=rows[k]; if(r.k!=='B'+k||r.degree!==16||r.scale!=='12')throw 'metadata';
  const z=J[k].reduce((z,t,n)=>z+t*a**BigInt(n)*d**BigInt(6-n),0n);
  const got=val(r.P.map(b36));if(got!==z)throw ['held-out outside old interpolation cube',X,k,got,z];
 }
 console.log('all 7 exact raw off-lattice rows',X.map(String).join(','));
}

