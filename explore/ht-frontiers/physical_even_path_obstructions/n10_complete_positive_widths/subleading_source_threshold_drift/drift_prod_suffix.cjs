function driftBuckets(X){
 const ks=[0,1,2,3,4,5,6], J=driftJets(X,ks),fs=J.a;
 const pa=Array.from({length:5},(_,i)=>fs**BigInt(4-i));
 return ks.map(k=>{
  const U=empty(7);
  for(let s=0;s<5;s++)if(eligibleJet(s,k)){
   const n=s+k-1,[L,M]=J.weights[k][s],c=pa[s];
   if(n>=0) {
    const t=6*(6-n)*(8-n)-6*s*(s-1)+k*(k-1);
    U[n]+=c*BigInt(t)*factB[n]*L;
   }
   if(n+1<=6)U[n+1]+=c*12n*factB[n+1]*M;
  }
  return U;
 });
}
function checkpoint(dir){
 const hash=crypto0.createHash('sha256').update(fs0.readFileSync(__filename)).digest('hex');
 for(let i=0;i<121;i++){
  const f=path0.join(dir,'block_'+i.toString().padStart(3,'0')+'.json');
  function load(){
   const v=JSON.parse(fs0.readFileSync(f,'utf8'));if(v.block!==i||v.hash!==hash||v.v.length!==121)throw ['wrong checkpoint',f];
  }
  if(fs0.existsSync(f)){load();continue}
  const v=[],t=Date.now();
  for(let j=0;j<121;j++){
   const X=[i/11|0,i%11,j/11|0,j%11].map(BigInt);
   v.push(driftBuckets(X).map(x=>x.map(y=>y.toString(36))));
  }
  fs0.writeFileSync(f+'.partial',JSON.stringify({block:i,hash,v}));fs0.renameSync(f+'.partial',f);load();
  console.log('atomic checkpoint',i,'elapsed ms',Date.now()-t);
 }
}
const path0=require('node:path'),crypto0=require('node:crypto');
if(process.env.DRIFT_PRODUCTION) checkpoint(process.env.DRIFT_PRODUCTION);

