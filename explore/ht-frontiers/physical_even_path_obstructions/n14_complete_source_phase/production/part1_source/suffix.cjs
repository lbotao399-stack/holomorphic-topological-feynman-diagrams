// r=2-only fixed old-width source replay. Append after immutable scorer prefix.
const rr=[X,Y,7,12], r2=2, inv2=inv(2);
function rawPure(o,b,klo=0,khi=7){
 const {a,d,k0,k1,h}=o,D=a+b*d;
 const K=k0.map((v,i)=>v.map((x,j)=>x+b*k1[i][j]));
 const bm=h.map((x,i)=>i===E?a:-b*x);
 const am=h.map((x,i)=>i===E?d:x+BigInt(flow[i])*D);
 const H=new Array(65536); H[0]=[1n,0n,0n,0n];
 function mark(mask){
   if(H[mask])return H[mask]; const bit=mask&-mask,i=31-Math.clz32(bit),R=mask^bit,odd=pop[mask]&1;
   const z=[0n,0n,0n,0n], h0=mark(R);
   for(let l=0;l<=3;l++)z[l]=odd?bm[i]*h0[l]:l?bm[i]*h0[l-1]:0n;
   for(let bits=R;bits;bits&=bits-1){const bit2=bits&-bits,j=31-Math.clz32(bit2),u=mark(R^bit2);
     if(K[i][j])for(let l=0;l<=3;l++)z[l]+=K[i][j]*u[l];
   }
   return H[mask]=z;
 }
 const out=Array(khi+1).fill(0n),f=Array(khi+1).fill(0n);
 for(const [curr,sg,mask] of signedMin){
   const g=mark(mask);
   const htot=sg*(a**3n*g[0]-6n*a*a*exDiv(g[1],b)+24n*a*exDiv(g[2],b*b)-48n*exDiv(g[3],b**3n));
   if(htot===0n)continue;
   f.fill(0n); f[0]=1n;
   let t=0;
   for(const i of curr){for(let k=Math.min(++t,khi);k>=0;k--)f[k]=am[i]*f[k]+(k?bm[i]*f[k-1]:0n);}
   for(let k=klo;k<=khi;k++)out[k]+=htot*f[k];
 }
 return out.map((x,k)=>k<klo?0n:exDiv(x,D**5n));
}
function rawPurePoly(xs,klo=0,khi=7,holds=[8n,13n]){
 const o=deleteData(xs),Y=Array.from({length:7},(_,j)=>rawPure(o,BigInt(j+1),klo,khi));
 const R=Array.from({length:khi+1},(_,k)=>k<klo?Array(7).fill(0n):interpInteger(Y.map(z=>z[k])));
 for(const b of holds){
   const z=rawPure(o,b,klo,khi);
   for(let k=klo;k<=khi;k++)if(R[k].reduceRight((x,y)=>x*b+y,0n)!==z[k])throw 'held-out raw b';
 }
 return R;
}
const mp=x=>typeof x==="bigint"?mod(Number(x%BigInt(P))):mod(x);
function polyInterp(pts,vals){
 const n=pts.length,out=Array(n).fill(0);
 for(let i=0;i<n;i++){
   let z=[1],den=1;
   for(let j=0;j<n;j++)if(i!==j){
     const q=[...z,0];
     z=q.map((_,k)=>mod((k?q[k-1]:0)-pts[j]*q[k]));
     den=mod(den*(pts[i]-pts[j]));
   }
   const scale=mod(vals[i]*inv(den));
   for(let k=0;k<n;k++)out[k]=mod(out[k]+scale*z[k]);
 }
 return out;
}
function qeval(x,a){return a.reduceRight((z,v)=>mod(z*x+v),0);}
function oldMod(xs){
 const A=Array.from({length:8},()=>Array(8).fill(0));
 for(let j=0;j<17;j++)if(j!==E){
   const k=rr.indexOf(j),w=k>=0?mp(xs[k]):(I2.has(j)||j===16?1000:1);
   for(let v=0;v<8;v++)for(let u=0;u<8;u++)A[v][u]=mod(A[v][u]+cc[j][v]*cc[j][u]*w);
 }
 const [a,U]=det(A,true);
 const V=Array.from({length:16},(_,i)=>Array.from({length:16},(_,j)=>form(U,i,j)));
 return {a,d:mod(a*V[E][E]),J:V[E][E],V};
}
function compactUnpairedPoint(o,rs,sz,hmax=7){
 const s=sz[0]*inv(sz[1])%P,t=mod(s*inv(o.J)),q=mod(1-s);
 if(!t||!q)throw 'invalid compact integration node';
 const n=2*rs,full=2**n-1,fn=full<<16;
 const {V,J}=o, h=V[E];
 const M=V.map((row,i)=>row.map((v,j)=>mod(v-mod(t*h[i])*h[j])));
 const mix=h.map((v,i)=>i===E?q:mod(-t*v));
 const a0=h.map((v,i)=>i===E?mod(q*J):mod(flow[i]+q*v));
 const a1=h.map((v,i)=>i===E?q:mod(-t*v));
 // Actual ungrouped 8 old + 2r new marks; no pair falling-factorial formula.
 const memo=new Int32Array(1<<(16+n)); memo.fill(-1); memo[0]=1;
 function haf(mask){
   if(memo[mask]>=0)return memo[mask];
   const bit=mask&-mask,i=31-Math.clz32(bit),R=mask^bit;
   let z=0;
   for(let bits=R;bits;bits&=bits-1){const bj=bits&-bits,j=31-Math.clz32(bj);
     const v=i>=16?mod(-t):j>=16?mix[i]:M[i][j];
     if(v)z=mod(z+v*haf(R^bj));
   }
   return memo[mask]=z;
 }
 const numer=Array(hmax+1).fill(0),f=Array(hmax+1);
 for(const [curr,_,sg,mask] of minors){
   const w=mod(sg*haf(mask|fn));if(!w)continue;
   f.fill(0);f[0]=1;let l=0;
   for(const i of curr){for(let k=Math.min(++l,hmax);k>=0;k--)f[k]=mod(a0[i]*f[k]+(k?a1[i]*f[k-1]:0));}
   for(let k=0;k<=hmax;k++)numer[k]=mod(numer[k]+w*f[k]);
 }
 let den=mod((rs%2?-1:1)*q*pow(t,rs));
 for(let j=1;j<2*rs;j+=2)den=mod(den*j);
 return numer.map(x=>mod(x*inv(den)));
}
function compactUnpaired(o,rs){
 const nodes=Array.from({length:7},(_,j)=>[j+1,8]), pts=nodes.map(([x,y])=>mod(x*inv(y))),
     vals=nodes.map(z=>compactUnpairedPoint(o,rs,z));
 const A=Array.from({length:8},(_,k)=>polyInterp(pts,vals.map(z=>z[k])));
 for(const sz of [[2,11],[3,11]]){
   const x=mod(sz[0]*inv(sz[1])),truth=compactUnpairedPoint(o,rs,sz);
   A.forEach((z,k)=>{if(qeval(x,z)!==truth[k])throw 'held-out compact s'});
 }
 return A.map(row=>mod(-inv(o.d)*row.reduce((z,a,n)=>{
   let t=fact[n]; for(let j=n+1;j<7;j++)t=mod(t*mod(rs+mod((2*j+3)*inv2)));
   return mod(z+a*t);
 },0)));  // sqrt(a) times the normalized Q=-F
}
function rawNorm(xs,A,rs=3){
 const o=deleteData(xs),a=mp(o.a),d=mp(o.d),scale=inv(mod(64*pow(a,11)*pow(d,7)%P));
 return A.map(row=>mod(-scale*row.reduce((z,x,n)=>{
   let y=fact[n]*pow(2,n)%P; for(let j=0;j<=5-n;j++)y=mod(y*(2*rs+3+2*j));
   return mod(z+mp(x)*mod(y*pow(a,4-Math.min(4,rs)+n)%P*pow(d,6-n)%P));
 },0)));
}
function molam(r,xi,y){ // normalized exact cube moments modulo P
 let f=[1,...Array(7).fill(0)];
 for(let j=0;j<2*r;j++){
   const g=Array(8).fill(0);
   for(let k=0;k<8;k++)for(let l=0;l<=k;l++)
     g[k]=mod(g[k]+choose[k][l]*f[k-l]%P*inv(l+1));
   f=g;
 }
 return f.map((_,k)=>f.slice(0,k+1).reduce((z,x,l)=>mod(z+mod(choose[k][l]*x)%P*pow(xi,k-l)%P*pow(y,l)),0));
}
function exCheck(xs){
 const o=deleteData(xs);
 const ppoly=rawPurePoly(xs);
 for(const b of [1n,5n,13n]){
    const cubed=ppoly.reduce((z,a,k)=>z+moment[2][k]*a.reduceRight((v,q)=>v*b+q,0n),0n);
    if(cubed!==allAt(o,b)[2])throw 'exact r=2 fixed source anchor not reproduced';
 }
 const O=oldMod(xs);
 if(O.a!==mp(o.a)||O.d!==mp(o.d))throw 'deletion/contraction modular geometry mismatch';
 const A=rawNorm(xs,ppoly),I=compactUnpaired(O,3);
 if(A.some((x,k)=>x!==I[k]))throw ['independent raw/compact modular mismatch',A,I];
 function at(x,y){return A.reduce((s,c,k)=>mod(s+c*molam(3,x,y)[k]),0);}
 const anchor=at(1000,1);
 const q1pure=compactUnpaired(O,1);
 const mm1=molam(1,1000,1);
 const q1anchor=q1pure.reduce((s,c,k)=>mod(s+c*mm1[k]),0);
 const r1Raw=interpInteger(Array.from({length:7},(_,j)=>allAt(o,BigInt(j+1))[0]));
 if(rawNorm(xs,[r1Raw],1)[0]!==mod(q1anchor*mp(DM)))throw 'r1 independent normalization sign';
 const signedNumer=ppoly.map(row=>-row.reduce((sum,v,n)=>{
   let t=2n**BigInt(n)*factB[n];for(let j=0;j<=5-n;j++)t*=BigInt(9+2*j);
   return sum+v*t*o.a**BigInt(1+n)*o.d**BigInt(6-n);
 },0n));
 const sig=x=>x>0n?1:x<0n?-1:0;
 const pureSigns=signedNumer.map(sig);
 const anchorSign=sig(signedNumer.reduce((z,x,k)=>z+x*moment[2][k],0n));

 const two=rawPurePoly(xs,0,3);
 if(two.slice(0,4).some((row,k)=>row.some((x,j)=>x!==ppoly[k][j])))throw 'four-channel projection mismatch';
 return {rawX:xs.map(String),QsqrtA_I:anchor,QsqrtA_pure:A,Q1sqrtA_I:q1anchor,pureSigns,anchorSign,
   probes:[[0,0],[0,1],[1000,1],[1200,1],[1,3]].map(([x,y])=>[x,y,at(x,y)])};
}

const fs2=require('node:fs'), crypto2=require('node:crypto');
const mode2=process.argv[2]||'probe';
if(mode2==='probe'){
 const points=[[0n,0n,0n,0n],[1n,1n,1n,1n],[3n,8n,2n,9n]];
 for(const x of points)console.log(JSON.stringify({p:P,...exCheck(x)}));
}else if(mode2==='tile5'){
 const start=Number(process.argv[3]),count=Number(process.argv[4]),file=process.argv[5],low=mode2==='tile5'?0:1;
 if(!Number.isInteger(start)||!Number.isInteger(count)||start<0||count<1||count>16||start+count>10000||!file)throw 'tile cap/range';
 const H={kind:low?'r2-pure-xi-four-channel':'r3-pure-xi-four-channel',firstIndex:start,count,side:10,sourcePowers:low?[1,2,3,4]:[0,1,2,3],rawDegreeB:6,
          producerSHA:crypto2.createHash('sha256').update(fs2.readFileSync(__filename)).digest('hex')};
 const coords=j=>[1000,100,10,1].map(k=>BigInt(Math.floor(j/k)%10));
 const part=file+'.stage';
 let rows=[];
 function readTile(name,finish){
   const U=fs2.readFileSync(name,'utf8'),len=U.lastIndexOf('\n')+1;
   if(!len||finish&&len!==U.length)throw 'missing complete header/row';
   const S=U.slice(0,len), J=S.trimEnd().split('\n').map(JSON.parse);
   if(JSON.stringify(H)!==JSON.stringify(J[0]))throw 'resume config mismatch';
   const R=J.slice(1);
   if(R.length>count||finish&&R.length!==count)throw 'resume row count';
   R.forEach((q,i)=>{
      if(q.index!==start+i||q.X.toString()!==coords(q.index).map(String).toString()||
         typeof q.a!=='string'||typeof q.d!=='string'||BigInt(q.a)<=0n||BigInt(q.d)<=0n||
         q.q.length!==4-low||q.q.some(row=>row.length!==7||row.some(c=>!/^[-]?[0-9a-z]+$/.test(c))))throw 'resume row validation';
   });
   if(!finish&&S.length!==U.length){
      const fix=part+'.repair.'+process.pid,fd=fs2.openSync(fix,'wx');
      fs2.writeSync(fd,S);fs2.fsyncSync(fd);fs2.closeSync(fd);fs2.renameSync(fix,part);
   }
   return R;
 }
 if(fs2.existsSync(file)){
   readTile(file,true);
   console.log(JSON.stringify({kind:'done',start,count,file,reused:true}));
 }else{
   if(!fs2.existsSync(part)){
     const first=part+'.init.'+process.pid,fd=fs2.openSync(first,'wx');
     fs2.writeSync(fd,JSON.stringify(H)+'\n');fs2.fsyncSync(fd);fs2.closeSync(fd);fs2.renameSync(first,part);
   }
   rows=readTile(part,false);
   const fd=fs2.openSync(part,'a');
   for(let i=rows.length;i<count;i++){
     const index=start+i,x=coords(index),poly=rawPurePoly(x,low,3,[8n,13n]),v=deleteData(x);
     fs2.writeSync(fd,JSON.stringify({index,X:x.map(String),a:String(v.a),d:String(v.d),q:poly.slice(low).map(row=>row.map(t=>t.toString(36)))})+'\n');
     fs2.fsyncSync(fd);
     if(process.memoryUsage().rss>384*1024*1024)throw '384 MiB r3 tile RSS cap';
   }
   fs2.closeSync(fd); readTile(part,true);fs2.renameSync(part,file);
   const dfd=fs2.openSync(require('node:path').dirname(file),'r');fs2.fsyncSync(dfd);fs2.closeSync(dfd);
   console.log(JSON.stringify({kind:'done',start,count,file,reused:false}));
 }
}else throw 'mode must be probe, tile4 or tile5';
