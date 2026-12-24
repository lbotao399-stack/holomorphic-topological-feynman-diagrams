/* A one-block cold replay without changing the frozen producer bytes or starting a full grid. */
const fs=require('node:fs'), vm=require('node:vm'),crypto=require('node:crypto');
const [prodFile,blockArg,checkpoint]=process.argv.slice(2);
const bi=Number(blockArg);
if(!prodFile||!checkpoint||!Number.isInteger(bi)||bi<0||bi>=121)throw 'usage: node cold_block.cjs drift_run.cjs BLOCK checkpoint.json';
let code=fs.readFileSync(prodFile,'utf8'),h=crypto.createHash('sha256').update(code).digest('hex');
code=code.replace(/^for\(const X of A\)check\(X,powers\);[\s\S]*?(?=const fs0=)/m,'');
code=code.replace(/^if\(process\.argv\[3\]\)checkCompact[^\n]*\n/m,'');
code=code.replace(/^if\(process\.env\.DRIFT_PRODUCTION\) checkpoint[^\n]*\n/m,'');
const ctx={require,process,console};vm.runInNewContext(code+';globalThis.evalBlock=driftBuckets;',ctx);
const rec=JSON.parse(fs.readFileSync(checkpoint,'utf8'));
if(rec.block!==bi||rec.hash!==h||rec.v.length!==121)throw 'invalid exact baseline checkpoint';
for(let j=0;j<121;j++){
 const X=[bi/11|0,bi%11,j/11|0,j%11].map(BigInt);
 const q=ctx.evalBlock(X).map(T=>T.map(t=>t.toString(36)));
 if(JSON.stringify(q)!==JSON.stringify(rec.v[j]))throw ['exact block mismatch',bi,j];
}
console.log('COLD checkpoint PASS',bi,'121 raw points 49 integer buckets each');

