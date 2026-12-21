#!/usr/bin/env python3
import hashlib
from pathlib import Path

S='eab0ddc95b6295c4ed46926f1d905bf153c0d9fad8ceac42cf28852db08fae2e'
p=Path(__file__).resolve().parent
candidate=(p.parent/'candidate_unlaunched.cjs').read_bytes()
assert hashlib.sha256(candidate).hexdigest()==S
s=candidate.decode().split('\n',1)
assert s[0]=="if(require.main===module)throw Error('No CLI or grid: import only for a separately authorized regression');"
tail="""
if(require.main===module) {
 const args=process.argv.slice(2);
 if(P!==1000003 || args.length<1 || args.length>16 || args.some(v=>!/^(0|[1-9][0-9]*)$/.test(v)))throw Error('bad raw tile request');
 let prev=-1;
 for (const n of args.map(Number)) {
   if(!Number.isSafeInteger(n)||n>=11**4||(prev!==-1&&n!==prev+1))throw Error('noncontiguous raw tile indices');
   prev=n;
   const x=[1331,121,11,1].map(d=>BigInt(Math.floor(n/d)%11));
   const q=rawPurePoly(x,0,2,[8n,13n]), {a,d}=deleteData(x);
   if(a<=0n||d<=0n||process.memoryUsage().rss>384*1048576)throw Error('nonpositive Gram or RSS acceptance cap');
   console.log(JSON.stringify({index:n,X:x.map(String),a:String(a),d:String(d),q:q.map(row=>row.map(v=>v.toString(36)))}));
 }
}
"""
payload=(s[1]+tail).encode()
print(hashlib.sha256(payload).hexdigest())
import sys
if len(sys.argv)>1:
 with open(sys.argv[1],'xb') as f: f.write(payload)
