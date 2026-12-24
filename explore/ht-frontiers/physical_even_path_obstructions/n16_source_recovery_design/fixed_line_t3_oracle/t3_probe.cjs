'use strict';
const fs=require('node:fs'),crypto=require('node:crypto'),Module=require('node:module'),path=require('node:path');
const candidate=path.resolve(process.argv[2]);
const source=fs.readFileSync(candidate);
if(crypto.createHash('sha256').update(source).digest('hex')!=='eab0ddc95b6295c4ed46926f1d905bf153c0d9fad8ceac42cf28852db08fae2e')throw Error('source pin');
let s=source.toString().split('\n').slice(1).join('\n');
// Independent compact recursion preserves the number of labeled choices explicitly.
const from=s.indexOf(' const memo=new Int32Array(1<<(16+n))');
const to=s.indexOf(' const numer=Array(hmax+1)',from);
if(from<0||to<from)throw Error('compact splice');
s=s.slice(0,from)+`
 const memo=new Int32Array((n+1)*65536); memo.fill(-1);
 function H(mask,j){
   const key=mask+j*65536;
   if(memo[key]>=0)return memo[key]; let z=0;
   if(!mask)z=!j?1:(j%2?0:mod((j-1)*mod(-t)*H(0,j-2)));
   else {
     const bit=mask&-mask,i=31-Math.clz32(bit),R=mask^bit;
     if(j)z=mod(j*mix[i]*H(R,j-1));
     for(let bs=R;bs;bs&=bs-1){
       const q=bs&-bs,k=31-Math.clz32(q); z=mod(z+M[i][k]*H(R^q,j));
     }
   }
   return memo[key]=z;
 }
 function haf(mask){return H(mask&65535,n);}
`+s.slice(to);
s+=`
function rawSlopePackets(o,b){
 const {a,d,k0,k1,h}=o,D=a+b*d,bm=h.map((v,i)=>i===E?a:-b*v),am=h.map((v,i)=>i===E?d:v+BigInt(flow[i])*D);
 const K=k0.map((row,i)=>row.map((v,j)=>v+b*k1[i][j]));
 const memo=new Map([[0,[1n,0n,0n,0n]]]);
 function match(mask){
   if(memo.has(mask))return memo.get(mask);
   const q=mask&-mask,i=31-Math.clz32(q),R=mask^q,t=match(R),odd=pop[mask]&1;
   const a=t.map((v,l)=>bm[i]*(odd?v:l?t[l-1]:0n));
   for(let bs=R;bs;bs&=bs-1){
     const v=bs&-bs,j=31-Math.clz32(v),f=K[i][j]; if(!f)continue;
     const m=match(R^v);for(let l=0;l<=3;l++)a[l]+=f*m[l];
   }
   memo.set(mask,a);return a;
 }
 const L=[0n,0n,0n,0n];
 for(const [curr,sg,mask] of signedMin){
   let F0=1n,F1=0n;
   for(const i of curr){F1=F1*am[i]+F0*bm[i]; F0*=am[i];}
   const H=match(mask);
   for(let l=0;l<=3;l++)L[l]+=sg*F1*H[l];
 }
 return L.map((v,l)=>exDiv(exDiv(v,b**BigInt(l))*a**BigInt(4-l),D**5n));
}
function W(l,n){
 // [r^4] (-1)^l 2^l(r)_fall,l * 2^n n! prod_{j=0}^{5-n}(2r+3+2j)
 let v=[1n,0n,0n,0n,0n];
 function step(u,w){v=v.map((f,i)=>u*f+(i?w*v[i-1]:0n));}
 for(let j=0;j<l;j++)step(BigInt(-j),1n);
 for(let j=0;j<=5-n;j++)step(BigInt(3+2*j),2n);
 return (l%2?-1n:1n)*2n**BigInt(l+n)*factB[n]*v[4];
}
function jetPoint(x){
 const o=deleteData(x), O=oldMod(x);
 if(mp(o.a)!==O.a||mp(o.d)!==O.d)throw Error('chart mismatch');
 const pts=Array.from({length:7},(_,i)=>BigInt(i+1));
 const data=pts.map(b=>rawSlopePackets(o,b));
 const L=Array.from({length:4},(_,l)=>interpInteger(data.map(v=>v[l])));
 for(const b of [8n,13n]){
   const z=rawSlopePackets(o,b);
   for(let l=0;l<4;l++)if(L[l].reduceRight((a,c)=>a*b+c,0n)!==z[l])throw Error('raw mask b holdout');
 }
 let scaled=0n;
 for(let l=0;l<=3;l++)for(let n=0;n<=6;n++){
   const w=W(l,n);
   if(n>l+2&&w!==0n)throw Error('mask failure');
   if(w)scaled-=w*L[l][n]*o.a**BigInt(n)*o.d**BigInt(6-n);
 }
 // scaled/64 is the exact old numerator of the pure second t-jet.
 // Independent compact/beta at 7 count values and a heldout eighth, in Qsqrt(a) units.
 const rvals=[1,2,3,4,5,6,7];
 const f=rvals.map(r=>compactUnpaired(O,r)[1]);
 const fit=polyInterp(rvals,f);
 const held=compactUnpaired(O,8)[1];
 if(held!==qeval(8,fit))throw Error('independent r=8 holdout');
 const check=mod(mp(scaled)*inv(mod(64*pow(O.a,11)*pow(O.d,7)%P)));
 if(check!==fit[4])throw Error('independent compact normalized second jet mismatch');
 return {p:P,widths:x.map(String),degreeCount:6,countHoldout:8,bHoldouts:[8,13],jetNumeratorTimes64:scaled.toString(),QsqrtASlopeSecondJet:check};
}

function fixedT3(x){
 const o=deleteData(x), O=oldMod(x), DM0=mp(DM);
 if (mp(o.a)!==O.a||mp(o.d)!==O.d)throw Error('Gram chart error');
 // r=5 is left out on purpose; retest full compact pure source independently.
 const rs=[1,2,3,4,6,7,8,9], comp=rs.map(v=>compactUnpaired(O,v));
 const cp=Array.from({length:8},(_,k)=>polyInterp(rs,comp.map(v=>v[k])));
 const r5=compactUnpaired(O,5);
 for(let k=0;k<8;k++)
    if(cp[k].slice(8-k).some(y=>y!==0)||qeval(5,cp[k])!==r5[k])throw Error('pure r5 heldout/count cap');
 const bpts=[1n,2n,3n,4n,5n,6n,7n];
 const rq=bpts.map(b=>allAt(o,b));
 const raw=Array.from({length:8},(_,k)=>interpInteger(rq.map(z=>z[k])));
 for(const b of [8n,13n]){
   const truth=allAt(o,b);
   if(raw.some((q,k)=>q.reduceRight((a,c)=>a*b+c,0n)!==truth[k]))throw Error('fixed-line b heldout');
 }
 const fixed=Array.from({length:8},(_,k)=>mod(rawNorm(x,[raw[k]],k+1)[0]*inv(DM0)));
 const c=r=>r===5?r5:comp[rs.indexOf(r)];
 for(let r=1;r<=8;r++){
   const M=molam(r,1000,1);
   if(c(r).reduce((a,v,j)=>mod(a+v*M[j]),0)!==fixed[r-1])throw Error('raw fixed-line vs compact heat mismatch at count '+r);
 }
 // A_j,S_j,T_j,U_j are forward t derivatives divided by factorial, on pure z coefficients.
 function deriv(t,j){
   let out=0;
   for(let k=j;k<=7-t;k++){
     let f=1;for(let i=0;i<j;i++)f=mod(f*(k-i));
     out=mod(out+f*cp[k][7-k-t]);
   }
   return out; // at z=1
 }
 const u=1000;
 const mul=(c,n,d)=>mod(mod(c*n)*inv(d));
 const pieces=[
   ['U(1)',deriv(3,0)],['uTprime',mul(deriv(2,1),u,1)],['Tsecond',mul(deriv(2,2),1,12)],
   ['u2Ssecond',mul(deriv(1,2),u*u,2)],['uSthird',mul(deriv(1,3),u,12)],
   ['Sfourth',mul(deriv(1,4),1,288)],['u3Athird',mul(deriv(0,3),u*u*u,6)],
   ['u2Afourth',mul(deriv(0,4),u*u,24)],['uAfifth',mul(deriv(0,5),u,288)],
   ['AfourthCumulant',mul(deriv(0,4),-1,1440)],['Asixth',mul(deriv(0,6),1,10368)]
 ];
 const fromHeat=pieces.reduce((a,z)=>mod(a+z[1]),0);
 const independent=polyInterp([1,2,3,4,5,6,7,8],fixed)[4]; // t³ in r^-7 Q
 if(fromHeat!==independent)throw Error('fixed-line t3 heat terms not same as raw fixed trajectory');
 return {p:P,widths:x.map(String),variableCountNodes:rs,fullPureR5Heldout:r5,pureC0r5:r5[0],
          rawFixedLineCountsVerified:[1,2,3,4,5,6,7,8],fixedLineR4Power:independent,heatPieces:pieces};
}
module.exports={fixedT3};

`;
const m=new Module(candidate,module);
m._compile(s,candidate);
if(![1000003,1000033].includes(Number(process.env.EVEN_PROBE_PRIME)))throw Error('select pinned prime');
console.log(JSON.stringify(m.exports.fixedT3([1n,2n,3n,1n])));
