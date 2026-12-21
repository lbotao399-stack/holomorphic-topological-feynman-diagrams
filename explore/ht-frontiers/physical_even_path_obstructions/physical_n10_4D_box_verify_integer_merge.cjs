#!/usr/bin/env node
const d=JSON.parse(require('fs').readFileSync(process.argv[2], 'utf8'));
const ACC=10n**55n,MN=21236503186857n,MD=10n**18n,T=10n**12n;
if(d.shards[0].b!==0||d.shards.at(-1).e!==1296||d.shards.some((o,i)=>BigInt(o.acc)!==ACC||BigInt(o.lo)>BigInt(o.hi)||(i&&o.b!==d.shards[i-1].e)))throw Error('bad nonoverlap/weights');
const ceil=(x,y)=>(x+y-1n)/y, Eg=ceil(16n*MN*ACC,5n**4n*7n*8n**11n*MD), En=ceil(16n*MN*ACC,5n**4n*T*MD);
const lo=d.shards.reduce((s,o)=>s+BigInt(o.lo),0n), hi=d.shards.reduce((s,o)=>s+BigInt(o.hi),0n);
for(const [k,x] of Object.entries({acc:ACC,lo,hi,Eg,En,lower:lo-Eg-En,upper:hi+Eg+En}))if(String(x)!==d[k])throw Error('merge '+k);
if(hi+Eg+En>=0n)throw Error('not negative');
console.log('exact signed interval',d.lower,d.upper,'over',d.acc);
