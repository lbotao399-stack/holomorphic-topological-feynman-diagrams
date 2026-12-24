const fs0=require('node:fs'), vm0=require('node:vm');
function checkCompact(file) {
 let src=fs0.readFileSync(file,'utf8');src=src.slice(0,src.indexOf("const fs=require"));
 vm0.runInNewContext(src+'; globalThis.ref={fullCompactGrid,coeffLagrange};', global.__compactEnv={PRIME:P,console});
 let total=0;
 for(const X of [[1n,1n,1n,1n],[8n,2n,5n,9n],[1000n,1000n,1000n,1000n]]){
  const o=driftJets(X,powers),raw=Array.from({length:7},(_,i)=>__compactEnv.ref.fullCompactGrid(X,[i+1,8],7));
  const d=mod(Number(o.d%BigInt(P))),a=mod(Number(o.a%BigInt(P))),J=d*inv(a)%P;
  const nel=__compactEnv.ref.fullCompactGrid(X,[2,9],7);
  for(let s=0;s<5;s++)for(const k of powers){
   const n=s+k-1;
   const cp=__compactEnv.ref.coeffLagrange(raw.map(v=>v[s][k]),Array.from({length:7},(_,j)=>(j+1)*inv(8)%P));
   const evalq=inv(9)*2%P;
   if(mod(cp.reduceRight((v,x)=>mod(v*evalq+x),0))!==nel[s][k])throw ['compact heldout q',X,s,k];
   if(!eligibleJet(s,k))continue;
   const [L,M]=o.weights[k][s],l=mod(Number(L%BigInt(P))),m=mod(Number(M%BigInt(P))),f=pow(a,-7-s);
   if(n>=0) {
    if(cp[n]!==l*f%P*pow(J,-n)%P||cp.slice(0,n).some(Boolean))throw ['compact leading',P,X,s,k,cp,l,f];
   }
   if(n+1<=6) {
    if(cp[n+1]!==mod(m-(6-n)*J%P*l)*f%P*pow(J,-n-1)%P)throw ['compact next',P,X,s,k,cp,m];
    total++;
   }
  }
 }
 console.log('Independent compact q leading and derivative signs both pass',P,total);
}
if(process.argv[3])checkCompact(process.argv[3]);

