'use strict';
const fs=require('node:fs'), crypto=require('node:crypto'), path=require('node:path'), Module=require('node:module');
const [candidate,merged,rawManifest]=process.argv.slice(2);
const sh=b=>crypto.createHash('sha256').update(b).digest('hex');
const expected='eab0ddc95b6295c4ed46926f1d905bf153c0d9fad8ceac42cf28852db08fae2e';
const raw=fs.readFileSync(candidate);
if(sh(raw)!==expected)throw Error('independent checker source SHA');
const p=Number(process.env.EVEN_PROBE_PRIME);
if(![1000003,1000033].includes(p))throw Error('select one confirmed prime');
const n=4,x=[11n,4n,13n,6n];
const code=raw.toString().split('\n').slice(1).join('\n')+
  '\nmodule.exports.direct=(x)=>{const g=oldMod(x);return {g,channels:compactUnpaired(g,4)};};\n';
const m=new Module(path.resolve(candidate),module);
m._compile(code,path.resolve(candidate));
const {g,channels}=m.exports.direct(x);
const mod=a=>{const v=a%BigInt(p);return v<0n?v+BigInt(p):v;};
const pow=(v,e)=>{let b=mod(v),u=1n;for(;e>0n;e>>=1n,b=mod(b*b))if(e&1n)u=mod(u*b);return u;};
const inv=x=>{if(!mod(x))throw Error('nongood probe denominator');return pow(x,BigInt(p-2));};
function from36(s){
 if(!/^(0|-?[1-9a-z][0-9a-z]*)$/.test(s))throw Error('bad coefficient encoding');
 const neg=s.startsWith('-');let v=0n;
 for(const x of (neg?s.slice(1):s))v=mod(v*36n+BigInt(parseInt(x,36)));
 return neg?mod(-v):v;
}
function ev(P,x,side){
 for(const v of [...x].reverse()){
  const a=[];
  for(let i=0;i<P.length;i+=side){ let y=0n; for(let j=side-1;j>=0;j--)y=mod(y*v+P[i+j]); a.push(y); }
  P=a;
 }
 if(P.length!==1)throw Error('tensor shape');
 return P[0];
}
const manifest=sh(fs.readFileSync(rawManifest));
let tensors=[];
for(let k=0;k<3;k++){
 const bytes=fs.readFileSync(path.join(merged,'newtonR4C'+k+'.json'));
 const z=JSON.parse(bytes);
 if(z.rawManifestSHA!==manifest || z.producer!=='2d49519886a3d78802c645054737d515e81d70f4abcaa8cf580f13d1563e587a'||
    z.k!=='R4C'+k||z.degree!==16||z.scale!==String(64n*4n**BigInt(7-k))||z.P.length!==17**4)throw Error('invalid merged tags');
 const a=ev(z.determinantRawA.map(BigInt),x,2),d=ev(z.determinantRawD.map(BigInt),x,2);
 if(a!==BigInt(g.a)||d!==BigInt(g.d))throw Error('independent Gram mismatch');
 // Undo 10^28 * 4^(k-7), align sqrt(a) times density using a^11 d^7.
 const v=mod(ev(z.P.map(from36),x,17)*4n**BigInt(7-k)*
   inv(BigInt(z.scale)*10n**28n*pow(a,11n)*pow(d,7n)));
 if(v!==BigInt(channels[k]))throw Error('independent off-lattice mismatch k='+k);
 tensors.push(sh(bytes));
}
console.log(JSON.stringify({kind:'r4-off-grid-passed',widths:x.map(String),p,channels:[0,1,2],tensors,rawManifestSHA:manifest}));
