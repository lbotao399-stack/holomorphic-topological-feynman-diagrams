function conditionCoherent(srcs,z,anchorA6){
 const j=JSON.parse(srcs[1]);for(let k=0;k<8;k++)if(Object.keys(j.polys[k][0]).length!==1||j.polys[k][0]['A'+k]!=='1')throw Error('limiting coefficient-one map');
 const half=z[2];if(half!==0&&half!==1)throw Error('exact A7 half');
 function Q(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<=0n)throw Error('positive rational denominator');let x=a<0n?-a:a,y=b;while(y){const t=x%y;x=y;y=t;}return [a/x,b/x];}
 const plus=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mm=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),ng=a=>[-a[0],a[1]],
 cmp=(a,b)=>{const n=a[0]*b[1]-b[0]*a[1];return n<0n?-1:n>0n?1:0},min=(a,b)=>cmp(a,b)<0?a:b,max=(a,b)=>cmp(a,b)>0?a:b,R=s=>Q(...s.split('/'));
 const add=(a,b)=>[plus(a[0],b[0]),plus(a[1],b[1])],neg=a=>[ng(a[1]),ng(a[0])],mul=(a,b)=>{const d=[mm(a[0],b[0]),mm(a[0],b[1]),mm(a[1],b[0]),mm(a[1],b[1])];return[d.reduce(min),d.reduce(max)]};
 const inv=a=>{if(cmp(a[0],Q(0))<=0)throw Error('positive reciprocal for conditioning');return[Q(a[1][1],a[1][0]),Q(a[0][1],a[0][0])];};
 const pow=(a,k)=>k<0?pow(inv(a),-k):k===0?[Q(1),Q(1)]:mul(a,pow(a,k-1)),and=(a,b)=>[max(a[0],b[0]),min(a[1],b[1])],out=a=>a.map(x=>x.join('/'));
 
 const W=[{"half":0,"face":0,"lo":"3631517/1000000","hi":"3631518/1000000"},{"half":0,"face":1,"lo":"3800207/1000000","hi":"3800208/1000000"},{"half":1,"face":0,"lo":"3690610/1000000","hi":"3690611/1000000"},{"half":1,"face":1,"lo":"3862859/1000000","hi":"3862860/1000000"}],Z0=z.slice(0,2).map(R),S=Array.from({length:8},(_,k)=>j.variables['A'+k].map(R)),E=[Q(-1,1000000000),Q(1,1000000000)];
 if(cmp(Z0[0],Q(3))<0||cmp(Z0[1],Q(4))>0||cmp(Z0[0],Z0[1])>0)throw Error('closed z interval in [3,4]');
 if(cmp(plus(S[0][0],E[0]),Q(-1,50000))<=0||cmp(plus(S[0][1],E[1]),Q(0))>=0)throw Error('axis low coefficient signs');
 for(let k=1;k<=6;k++)if(cmp(plus(S[k][0],E[0]),k===6?Q(10):k===5?Q(1,10):Q(0))<=0)throw Error('axis positive coefficient');
 if(cmp(plus(S[7][1],E[1]),Q(0))>=0)throw Error('axis negative leading coefficient');
 const mid=mm(plus(S[7][0],S[7][1]),Q(1,2));S[7]=half===0?[S[7][0],mid]:[mid,S[7][1]];
 const before=[out(S[6]),out(S[7])],cuts=[];
 const proveFace=(v,x)=>{
  const zt=R(v);
  let acc=Q(0),p=Q(1);
  for(let k=0;k<8;k++){acc=plus(acc,mm(plus(S[k][x],E[x]),p));p=mm(p,zt);}
  return cmp(acc,Q(0));
 };
 for(const x of W.filter(x=>x.half===half))if(proveFace(x.lo,x.face)<=0||proveFace(x.hi,x.face)>=0)throw Error('axis support endpoint replay');
 const corridor=[R(W[2*half].lo),R(W[2*half+1].hi)],Z=and(Z0,corridor);
 if(cmp(Z[0],Z[1])>0)return {tuple:z.slice(),before,cuts,empty:true,emptyReason:'axis support',corridor:out(corridor),clipped:out(Z)};
 if(anchorA6)S[6]=and(S[6],anchorA6.map(R));
 let inner=out(Z).concat(half);const zp=(x,k)=>k<0?zp(Q(x[1],x[0]),-k):k===0?Q(1):mm(x,zp(x,k-1));
 function T(v,u){let a=Q(0);for(let k=0;k<=5;k++)a=plus(a,mm(plus(S[k][u],E[u]),zp(v,k-6)));return a;}
 function image(k,x){const v=Z[x],u=1-x,ext=T(v,u);
  if(k===6)return ng(plus(plus(mm(v,plus(S[7][u],E[u])),ext),E[u]));
  return ng(plus(mm(plus(plus(S[6][u],E[u]),ext),Q(v[1],v[0])),E[u]));
 }
 // Both scalar right-hand sides are increasing in z throughout [3,4].
 for(let i=0;i<2;i++)for(const k of [6,7]){
  const rhs=[image(k,0),image(k,1)],next=and(S[k],rhs);
  if(cmp(rhs[0],rhs[1])>0)throw Error('monotone coherent endpoint order');
  cuts.push({i,k,prior:out(S[k]),rhs:out(rhs),intersection:out(next)});S[k]=next;
  if(cmp(next[0],next[1])>0)return {tuple:z.slice(),innerTuple:inner,before,cuts,empty:true,emptyReason:'coherent primitive image',corridor:out(corridor)};
 }
 return {tuple:z.slice(),innerTuple:inner,before,cuts,empty:false,A6:out(S[6]),A7:out(S[7]),corridor:out(corridor)};

}

function conditionGeometry(srcs,z){
 const j=JSON.parse(srcs[1]);for(let k=0;k<8;k++)if(Object.keys(j.polys[k][0]).length!==1||j.polys[k][0]['A'+k]!=='1')throw Error('limiting coefficient-one map');
 const half=z[2];if(half!==0&&half!==1)throw Error('exact A7 half');
 function Q(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<=0n)throw Error('positive rational denominator');let x=a<0n?-a:a,y=b;while(y){const t=x%y;x=y;y=t;}return [a/x,b/x];}
 const plus=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mm=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),ng=a=>[-a[0],a[1]],
 cmp=(a,b)=>{const n=a[0]*b[1]-b[0]*a[1];return n<0n?-1:n>0n?1:0},min=(a,b)=>cmp(a,b)<0?a:b,max=(a,b)=>cmp(a,b)>0?a:b,R=s=>Q(...s.split('/'));
 const add=(a,b)=>[plus(a[0],b[0]),plus(a[1],b[1])],neg=a=>[ng(a[1]),ng(a[0])],mul=(a,b)=>{const d=[mm(a[0],b[0]),mm(a[0],b[1]),mm(a[1],b[0]),mm(a[1],b[1])];return[d.reduce(min),d.reduce(max)]};
 const inv=a=>{if(cmp(a[0],Q(0))<=0)throw Error('positive reciprocal for conditioning');return[Q(a[1][1],a[1][0]),Q(a[0][1],a[0][0])];};
 const pow=(a,k)=>k<0?pow(inv(a),-k):k===0?[Q(1),Q(1)]:mul(a,pow(a,k-1)),and=(a,b)=>[max(a[0],b[0]),min(a[1],b[1])],out=a=>a.map(x=>x.join('/'));
 const Z=z.slice(0,2).map(R),S=Array.from({length:8},(_,k)=>j.variables['A'+k].map(R)),E=[Q(-1,1000000000),Q(1,1000000000)];
 if(cmp(Z[0],Q(0))<=0||cmp(Z[0],Z[1])>0)throw Error('closed positive z interval');
 const mid=mm(plus(S[7][0],S[7][1]),Q(1,2));S[7]=half===0?[S[7][0],mid]:[mid,S[7][1]];
 const before=[out(S[6]),out(S[7])],cuts=[],T=Array.from({length:6},(_,k)=>mul(add(S[k],E),pow(Z,k-6))).reduce(add);
 for(let i=0;i<2;i++)for(const k of [6,7]){
  const rhs=k===6?neg(add(add(mul(Z,add(S[7],E)),T),E)):add(neg(mul(add(add(S[6],E),T),inv(Z))),E);
  const next=and(S[k],rhs);cuts.push({i,k,prior:out(S[k]),rhs:out(rhs),intersection:out(next)});S[k]=next;
  if(cmp(next[0],next[1])>0)return {tuple:z.slice(),before,cuts,empty:true};
 }
 return {tuple:z.slice(),before,cuts,empty:false,A6:out(S[6]),A7:out(S[7])};
}


const fs=require('node:fs'),crypto=require('node:crypto'),assert=require('node:assert/strict');
const p=process.argv.slice(2);assert(p.length>=3,'OLD ALIGNED plan|prove|proveRepair|verify [bounds or exact receipt files], packed fixed-entry stream on stdin');
const sha=['9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04','02822b98d1db0d10f38b2fb90013332943bc82a1099b000534e529a751d43bef'];
const inp=p.slice(0,2).map((f,i)=>{const b=fs.readFileSync(f);assert.equal(crypto.createHash('sha256').update(b).digest('hex'),sha[i]);return b.toString('utf8');});
const Z=[["363151/100000","363874/100000"],["363874/100000","364597/100000"],["364597/100000","365320/100000"],["365320/100000","366043/100000"],["366043/100000","366766/100000"],["366766/100000","367489/100000"],["367489/100000","368212/100000"],["368212/100000","368935/100000"],["368935/100000","369658/100000"],["369658/100000","370381/100000"],["370381/100000","371104/100000"],["371104/100000","371827/100000"],["371827/100000","372550/100000"],["372550/100000","373273/100000"],["373273/100000","373996/100000"],["373996/100000","374719/100000"],["374719/100000","375400/100000"],["377700/100000","378334/100000"],["378334/100000","379057/100000"],["379057/100000","379780/100000"],["379780/100000","380503/100000"],["380503/100000","381226/100000"],["381226/100000","381949/100000"],["381949/100000","382672/100000"],["382672/100000","383395/100000"],["383395/100000","384118/100000"],["384118/100000","384841/100000"],["384841/100000","385564/100000"],["385564/100000","386287/100000"],["3754/1000","376165/100000"],["376165/100000","376888/100000"],["376888/100000","3777/1000"]],q=Z.flatMap(a=>[[...a,0],[...a,1]]),B=1n<<92n, masks=Array(64).fill(0), rows=[];
const rat=s=>s.split('/').map(BigInt),eq=(x,y)=>{const [a,b]=rat(x),[c,d]=rat(y);assert(b>0n&&d>0n);assert.equal(a*d,c*b);};
function between(x,y,k,n){const[a,b]=rat(x),[c,d]=rat(y);return String(BigInt(n-k)*a*d+BigInt(k)*c*b)+'/'+String(BigInt(n)*b*d);}
function num(s){const [a,b]=rat(s);assert.equal(b,B);return a;}
function lt(n,a,b){assert(BigInt(b)*BigInt(n)<BigInt(a)*B);}
function accept(r,t){
 assert.deepEqual([...r.z,r.branch],t);assert(num(r.negK[0])>0n);assert.equal(r.denominators.length,2);for(const p of r.denominators)assert(num(p[0])>0n);
 assert.equal(r.contraction.length,2);for(const [l,u] of r.contraction)assert(BigInt(l)>0n&&BigInt(l)<=BigInt(u)&&2n*BigInt(u)<B);
 assert.equal(r.normalization,'F=H/h^6; D=-H_h/h^6; P=-H_y/(u h^6)');
 for(let j=0;j<2;j++){lt(r.de[j],-([73,67][j]),100);lt(r.du[j],[92,85][j],100);lt(r.el[j],-([330217,372617][j]),40000);lt(r.eu[j],[333383,375383][j],40000);}
 const[a,b,g,ng]=r.compare[0];lt(a,43166,40000);lt(b,-41554,40000);lt(g,89,1000);return [a,b,g,ng,r.eu[1],r.du[0]];
}

const bytes=Buffer.from(fs.readFileSync(0,'utf8').replace(/\s/g,''),'base64'), chunks=[];assert.equal(bytes.length%2,0);
let dictionary=[],prev='';
for(let i=0;i<bytes.length;i+=2){
 const index=bytes[i]|(bytes[i+1]<<8);
 if(index===256){dictionary=[];prev='';continue;}
 const item=index<256?String.fromCharCode(index):dictionary[index-257]??(index===dictionary.length+257&&prev?prev+prev[0]:null);
 assert.notEqual(item,null);if(prev)dictionary.push(prev+item[0]);chunks.push(item);prev=item;
}
const verified=[];const exactPayload=chunks.join('');assert.equal(exactPayload.length,567894);assert.equal(exactPayload.split('\n').length,76);
for(const line of exactPayload.split('\n')){

 if(!line.trim())continue;const o=JSON.parse(line);verified.push(o);

 
 if((o.mode==='contractA6next'||o.mode==='contractA6right'||o.mode==='contractA6end'||o.mode==='contractA6left24'||o.mode==='contractA6left26'||o.mode==='contractA6band28'||o.mode==='contractA6band32'||o.mode==='contractA6band36'||o.mode==='contractA6band40')&&o.event==='activeComposite'){
  const {i,depth,k,mask}=o;
  if(o.mode==='contractA6right'){assert.equal(i,61);assert.equal(depth,1);assert.equal(k,1);assert.equal(mask,12);}else if(o.mode==='contractA6end'){assert.equal(i,63);assert.equal(depth,0);assert.equal(k,0);assert.equal(mask,15);}else if(o.mode==='contractA6left24'){assert.equal(i,24);assert.equal(depth,2);assert(Number.isInteger(k)&&k>=0&&k<4);assert.equal(mask,1<<k);}else if(o.mode==='contractA6left26'){assert.equal(i,26);assert.equal(depth,2);assert(Number.isInteger(k)&&k>=0&&k<4);assert.equal(mask,1<<k);}else if(o.mode==='contractA6band28'||o.mode==='contractA6band32'||o.mode==='contractA6band36'||o.mode==='contractA6band40'){const lo=o.mode==='contractA6band28'?28:o.mode==='contractA6band32'?32:o.mode==='contractA6band36'?36:40;assert(Number.isInteger(i)&&i>=lo&&i<lo+4);assert.equal(depth,0);assert.equal(k,0);assert.equal(mask,15);}else{assert(Number.isInteger(i)&&i>=60&&i<64);assert.equal(depth,2);assert(Number.isInteger(k)&&k>=0&&k<4);assert.equal(mask,1<<k);}
  const n=2**depth,orig=q[i],t=o.tuple;eq(t[0],between(orig[0],orig[1],k,n));eq(t[1],between(orig[0],orig[1],k+1,n));assert.equal(t[2],orig[2]);
  const base=conditionCoherent(inp,t);assert(!base.empty);assert.deepEqual(o.base,base);
  const [x,y]=base.A6,m=between(x,y,1,2);assert.equal(o.children.length,2);
  const w=[[x,m],[m,y]],measures=[];
  for(let j=0;j<2;j++){
   const c=o.children[j];eq(c.box[0],w[j][0]);eq(c.box[1],w[j][1]);const g=conditionCoherent(inp,t,c.box);assert.deepEqual(c.geom,g);
   if(g.empty){assert.equal(c.event,'empty');measures.push(null);}else{assert.equal(c.event,'active');assert.deepEqual(c.bad,[]);measures.push(accept(c.r,g.innerTuple));}
  }
  assert((masks[i]&mask)===0,JSON.stringify({overlap:i,t,mask}));masks[i]|=mask;
  rows.push({i,mask,tuple:t,event:'activeComposite',measures});continue;
 }

 if(o.mode==='contractA6'){
  const i=59,mask=8;assert.equal(o.event,'activeComposite');assert.equal(o.i,i);assert.equal(o.depth,2);assert.equal(o.k,3);assert.equal(o.mask,mask);
  const orig=q[i],t=o.tuple;eq(t[0],between(orig[0],orig[1],3,4));eq(t[1],orig[1]);assert.equal(t[2],orig[2]);
  const base=conditionCoherent(inp,t);assert(!base.empty);assert.deepEqual(o.base,base);
  const [x,y]=base.A6,m=between(x,y,1,2);assert.equal(o.children.length,2);
  const gWant=[[x,m],[m,y]],measures=[];
  for(let j=0;j<2;j++){
   const c=o.children[j];eq(c.box[0],gWant[j][0]);eq(c.box[1],gWant[j][1]);
   const g=conditionCoherent(inp,t,c.box);assert(!g.empty);assert.deepEqual(c.geom,g);
   const r=c.r;assert(num(r.D0[0])>0n);assert(r.residuals.some(x=>BigInt(x.upper)<0n));measures.push(accept(r,g.innerTuple));
  }
  assert((masks[i]&mask)===0,JSON.stringify({overlap:i,t,mask}));masks[i]|=mask;
  rows.push({i,mask,tuple:t,event:'activeComposite',measures});continue;
 }

 if(!((o.mode==='contract'&&o.r)||((o.mode==='contractg'||o.mode==='contracth')&&['active','empty'].includes(o.event))))continue;
 const i=o.i;assert(Number.isInteger(i)&&0<=i&&i<64);const orig=q[i];let mask,t,measures,e;
 if(o.mode==='contract'){mask=15;t=orig;e='active';measures=accept(o.r,t);}
 else {
  const {depth,k}=o;assert(Number.isInteger(depth)&&0<=depth&&depth<=2);const n=2**depth;assert(Number.isInteger(k)&&0<=k&&k<n);
  t=o.tuple;eq(t[0],between(orig[0],orig[1],k,n));eq(t[1],between(orig[0],orig[1],k+1,n));assert.equal(t[2],orig[2]);
  mask=depth===0?15:depth===1?3<<(2*k):1<<k;assert.equal(o.mask,mask);
  const coherent=o.mode==='contracth',g=(coherent?conditionCoherent:conditionGeometry)(inp,t);assert.deepEqual(o.geometry,g);e=o.event;assert.equal(g.empty,e==='empty');measures=e==='active'?accept(o.result,coherent?g.innerTuple:t):null;
 }
 assert((masks[i]&mask)===0,JSON.stringify({overlap:i,t,mask}));masks[i]|=mask;
 rows.push({i,mask,tuple:t,event:e,measures});
}
assert(masks.every(x=>x===15),JSON.stringify(masks.flatMap((x,i)=>x===15?[]:[[i,x]])));
rows.sort((a,b)=>a.i-b.i||a.mask-b.mask);
console.log(JSON.stringify({coverage:'256 dyadic interior quarters',active:rows.filter(x=>x.event==='active'||x.event==='activeComposite').length,empty:rows.filter(x=>x.event==='empty').length}));

function hybridConditionGeometry(srcs,z,anchorA6){
 const j=JSON.parse(srcs[1]);for(let k=0;k<8;k++)if(Object.keys(j.polys[k][0]).length!==1||j.polys[k][0]['A'+k]!=='1')throw Error('limiting coefficient-one map');
 const half=z[2];if(half!==0&&half!==1)throw Error('exact A7 half');
 function Q(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<=0n)throw Error('positive rational denominator');let x=a<0n?-a:a,y=b;while(y){const t=x%y;x=y;y=t;}return [a/x,b/x];}
 const plus=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mm=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),ng=a=>[-a[0],a[1]],
 cmp=(a,b)=>{const n=a[0]*b[1]-b[0]*a[1];return n<0n?-1:n>0n?1:0},min=(a,b)=>cmp(a,b)<0?a:b,max=(a,b)=>cmp(a,b)>0?a:b,R=s=>Q(...s.split('/'));
 const add=(a,b)=>[plus(a[0],b[0]),plus(a[1],b[1])],neg=a=>[ng(a[1]),ng(a[0])],mul=(a,b)=>{const d=[mm(a[0],b[0]),mm(a[0],b[1]),mm(a[1],b[0]),mm(a[1],b[1])];return[d.reduce(min),d.reduce(max)]};
 const inv=a=>{if(cmp(a[0],Q(0))<=0)throw Error('positive reciprocal for conditioning');return[Q(a[1][1],a[1][0]),Q(a[0][1],a[0][0])];};
 const pow=(a,k)=>k<0?pow(inv(a),-k):k===0?[Q(1),Q(1)]:mul(a,pow(a,k-1)),and=(a,b)=>[max(a[0],b[0]),min(a[1],b[1])],out=a=>a.map(x=>x.join('/'));
 
 const W=[{"half":0,"face":0,"lo":"3631517/1000000","hi":"3631518/1000000"},{"half":0,"face":1,"lo":"3800207/1000000","hi":"3800208/1000000"},{"half":1,"face":0,"lo":"3690610/1000000","hi":"3690611/1000000"},{"half":1,"face":1,"lo":"3862859/1000000","hi":"3862860/1000000"}],Z0=z.slice(0,2).map(R),S=Array.from({length:8},(_,k)=>j.variables['A'+k].map(R)),E=[Q(-1,1000000000),Q(1,1000000000)];
 if(cmp(Z0[0],Q(3))<0||cmp(Z0[1],Q(4))>0||cmp(Z0[0],Z0[1])>0)throw Error('closed z interval in [3,4]');
 if(cmp(plus(S[0][0],E[0]),Q(-1,50000))<=0||cmp(plus(S[0][1],E[1]),Q(0))>=0)throw Error('axis low coefficient signs');
 for(let k=1;k<=6;k++)if(cmp(plus(S[k][0],E[0]),k===6?Q(10):k===5?Q(1,10):Q(0))<=0)throw Error('axis positive coefficient');
 if(cmp(plus(S[7][1],E[1]),Q(0))>=0)throw Error('axis negative leading coefficient');
 const mid=mm(plus(S[7][0],S[7][1]),Q(1,2));S[7]=half===0?[S[7][0],mid]:[mid,S[7][1]];
 const before=[out(S[6]),out(S[7])],cuts=[];
 const proveFace=(v,x)=>{
  const zt=R(v);
  let acc=Q(0),p=Q(1);
  for(let k=0;k<8;k++){acc=plus(acc,mm(plus(S[k][x],E[x]),p));p=mm(p,zt);}
  return cmp(acc,Q(0));
 };
 for(const x of W.filter(x=>x.half===half))if(proveFace(x.lo,x.face)<=0||proveFace(x.hi,x.face)>=0)throw Error('axis support endpoint replay');
 const corridor=[R(W[2*half].lo),R(W[2*half+1].hi)],Z=and(Z0,corridor);
 if(cmp(Z[0],Z[1])>0)return {tuple:z.slice(),before,cuts,empty:true,emptyReason:'axis support',corridor:out(corridor),clipped:out(Z)};
 if(anchorA6)S[6]=and(S[6],anchorA6.map(R));
 let inner=out(Z).concat(half);const zp=(x,k)=>k<0?zp(Q(x[1],x[0]),-k):k===0?Q(1):mm(x,zp(x,k-1));
 function T(v,u){let a=Q(0);for(let k=0;k<=5;k++)a=plus(a,mm(plus(S[k][u],E[u]),zp(v,k-6)));return a;}
 function image(k,x){const v=Z[x],u=1-x,ext=T(v,u);
  if(k===6)return ng(plus(plus(mm(v,plus(S[7][u],E[u])),ext),E[u]));
  return ng(plus(mm(plus(plus(S[6][u],E[u]),ext),Q(v[1],v[0])),E[u]));
 }
 // Both scalar right-hand sides are increasing in z throughout [3,4].
 for(let i=0;i<2;i++)for(const k of [6,7]){
  const rhs=[image(k,0),image(k,1)],next=and(S[k],rhs);
  if(cmp(rhs[0],rhs[1])>0)throw Error('monotone coherent endpoint order');
  cuts.push({i,k,prior:out(S[k]),rhs:out(rhs),intersection:out(next)});S[k]=next;
  if(cmp(next[0],next[1])>0)return {tuple:z.slice(),innerTuple:inner,before,cuts,empty:true,emptyReason:'coherent primitive image',corridor:out(corridor)};
 }
 return {tuple:z.slice(),innerTuple:inner,before,cuts,empty:false,A6:out(S[6]),A7:out(S[7]),corridor:out(corridor)};

}

function minima(srcs,range,contract,conditioning){
const [old,j]=srcs.map(JSON.parse), jData=j, D=1n<<92n, nms=[...Object.keys(j.variables).sort(),...Array.from({length:36},(_,i)=>'e'+i),'z','h7','h8'];
function fl(a,b){if(b<0n){a=-a;b=-b}return a/b-(a%b<0n?1n:0n)}
const ce=(a,b)=>-fl(-a,b), abs=x=>x<0n?-x:x, min=(x,y)=>x<y?x:y,max=(x,y)=>x>y?x:y, Z=()=>Array(nms.length).fill(0n);
function rat(s){let [a,b='1']=String(s).split('/');return [BigInt(a),BigInt(b)]}
const qq=(a,b)=>[a[0]*b[0],a[1]*b[1]], plus=(a,b)=>[a[0]*b[1]+a[1]*b[0],a[1]*b[1]], minus=(a,b)=>plus(a,[-b[0],b[1]]);
const F=(c,g=Z(),l=0n,u=0n)=>({c,g,l,u});
function unit(a,b=a,name){const [an,ad]=rat(a),[bn,bd]=rat(b),l=fl(an*D,ad),u=ce(bn*D,bd),c=fl(l+u,2n),g=Z(); if(name){g[nms.indexOf(name)]=max(c-l,u-c);return F(c,g)} return F(c,g,l-c,u-c)}
const sum=(a,b)=>F(a.c+b.c,a.g.map((x,i)=>x+b.g[i]),a.l+b.l,a.u+b.u);
function scale(x,a,b=1n){if(b<0n){a=-a;b=-b}let c=fl(x.c*a,b),r=ce(x.c*a,b)-c,g=x.g.map(i=>fl(i*a,b));for(let i=0;i<g.length;i++)r+=ce(x.g[i]*a,b)-g[i];return F(c,g,fl(min(x.l*a,x.u*a),b)-r,ce(max(x.l*a,x.u*a),b)+r)}
const sub=(a,b)=>sum(a,scale(b,-1n)), rad=x=>x.g.reduce((s,a)=>s+abs(a),0n), bd=x=>[x.c-rad(x)+x.l,x.c+rad(x)+x.u];
function prod(a,b){let A=rad(a),B=rad(b),p=[(-A+a.l)*(-B+b.l),(-A+a.l)*(B+b.u),(A+a.u)*(-B+b.l),(A+a.u)*(B+b.u)], q=a.c*b.c,c=fl(q,D), e=ce(q,D)-c,g=a.g.map((x,i)=>{let y=x*b.c+b.g[i]*a.c,f=fl(y,D);e+=ce(y,D)-f;return f});return F(c,g,fl(p.reduce(min)+min(a.c*b.l,a.c*b.u)+min(b.c*a.l,b.c*a.u),D)-e,ce(p.reduce(max)+max(a.c*b.l,a.c*b.u)+max(b.c*a.l,b.c*a.u),D)+e)}
function inv(a){let [l,u]=bd(a);if(l<=0n)throw Error('positive reciprocal');let c=fl(D*D,a.c),r=ce(D*D,a.c)-c,den=a.c*a.c,g=a.g.map(i=>{let q=-D*D*i,f=fl(q,den);r+=ce(q,den)-f;return f}),w=max(abs(l-a.c),abs(u-a.c));return F(c,g,fl(-D*D*a.u,den)-r,ce(-D*D*a.l,den)+ce(w*w*D*D,den*l)+r)}
const div=(a,b)=>prod(a,inv(b)), pw=(x,k)=>{if(k<0)return pw(inv(x),-k);let a=unit(1);for(let i=0;i<k;i++)a=prod(a,x);return a};
const out=x=>bd(x).map(v=>String(v)+'/'+String(D));
const C=(a,b)=>{let c=1n;for(let i=1;i<=b;i++)c=c*BigInt(a-i+1)/BigInt(i);return c};
for(const [k,v] of Object.entries(j.variables)){let o=old.boxes[k];if(!o)throw Error('missing old symbol');for(let i=0;i<2;i++){let d=minus(rat(v[i]),rat(o[i]))[0];if((i===0 ? d<0n : d>0n)!==(k==='O5'))throw Error('nesting '+k)}}
for(let k=0;k<8;k++)for(let i=0;i<j.polys[k].length;i++){let a=j.polys[k][i],b=old.affineCoefficients[k][i];if(Object.keys(a).length!==Object.keys(b).length||Object.keys(a).some(k=>minus(rat(a[k]),rat(b[k]))[0]!==0n))throw Error('coefficient normalization')}
let V={};for(let k of Object.keys(j.variables)){let v=k==='O5'?old.boxes[k]:j.variables[k];V[k]=unit(...v,k)}
let ei=0;
let map=j.polys.map((terms,k)=>terms.map((a,i)=>({...a,['e'+ei++]: '1'})));
if(ei!==36)throw Error('error count');for(let i=0;i<36;i++)V['e'+i]=unit('-1/1000000000','1/1000000000','e'+i);
function ck(k,r,order){let f={},a=F(0n);for(let i=0;i<map[k].length;i++){if(!r&&i!==order)continue;let q=r?[1n,BigInt(r)**BigInt(i)]:[1n,1n];for(let [x,s] of Object.entries(map[k][i]))f[x]=plus(f[x]||[0n,1n],qq(q,rat(s)))}for(let [x,q] of Object.entries(f))if(q[0])a=sum(a,scale(V[x],...q));return a}
const moment=(r,i)=>{let R=BigInt(r);return i===0?[1n,1n]:i===2?[1n,6n*R]:i===4?[5n*R-1n,60n*R**3n]:[35n*R*R-21n*R+4n,504n*R**5n]};
function solve(lo,hi,branch){if(branch!==undefined){let a=rat(j.variables.A7[0]),b=rat(j.variables.A7[1]), w=minus(b,a), e=i=>plus(a,qq(w,[BigInt(i),2n])).join('/');V.A7=unit(e(branch),e(branch+1),'A7')};if(conditioning){if(conditioning.empty||JSON.stringify(conditioning.innerTuple)!==JSON.stringify([lo,hi,branch]))throw Error('authentic conditional geometry key');V.A6=unit(...conditioning.A6,'A6');V.A7=unit(...conditioning.A7,'A7');}
const a=scale(ck(7,0,0),-1n), invA=inv(a);
let z=unit(lo,hi,'z');
if(bd(z)[0]<=0n||bd(z)[1]>=4n*D||100n*bd(a)[0]<=285n*D||100n*bd(a)[1]>=296n*D)throw Error('contraction chart');const l0=Array.from({length:7},(_,k)=>prod(ck(k,0,0),pw(z,k-7))).reduce(sum,ck(7,0,0));function correctedLower(x){let b=bd(x)[0];for(let i=-8;i<=8;i++){let q=bd(sub(x,scale(l0,BigInt(i),4n)))[0];b=max(b,q)}return b} function data(h,r,y=z){let x=div(y,h),p=Array.from({length:8},(_,i)=>pw(x,i)); const m=(k,i,mode)=>scale(p[mode===2?i-1:i],...qq(moment(r,i),[C(k,i)*BigInt(mode===1?k-i:mode===2?i:1),1n]));const mk=(k,mode=0)=>{let u=F(0n);for(let i=mode===2?2:0;i<=k;i+=2)u=sum(u,m(k,i,mode));return u};return [p,mk]}
function row(r){let c=Array.from({length:8},(_,k)=>ck(k,r,0)),h0=prod(c[6],invA);
function phi(h){let [p,m]=data(h,r), corr=F(0n);for(let i=2;i<=6;i+=2)corr=sum(corr,scale(p[i],...qq(moment(r,i),[i===4?20n:6n,1n])));corr=prod(h,corr);let d=F(0n);
for(let k=0;k<6;k++)d=sum(d,prod(c[k],prod(pw(h,k-6),m(k))));
return sum(h0,div(sub(prod(d,invA),corr),m(6)))}
const floor=unit(r===1?'16':r===2?'99/10':r===3?'7':r===4?'6':r===5?'11/2':r===6?'21/4':r===7?'5':'39/8'), cap=unit(r===1?'87/5':r===2?'21/2':r===3?'87/10':r===4?'149/20':r===5?'67/10':r===6?'309/50':r===7?'29/5':'138/25'); const highResidual=sub(phi(cap),cap), lowResidual=sub(phi(floor),floor); if(correctedLower(lowResidual)<=0n||bd(highResidual)[1]>=0n||bd(sub(h0,cap))[0]<=0n||bd(sub(h0,floor))[1]*BigInt(r)>=(r===8?16n:r===7?14n:r===6?12n:r===5?10n:r===4?8n:r===3?9n:5n)*D)throw Error('physical faces row '+r+' '+JSON.stringify([out(lowResidual),out(highResidual),out(h0)])); if(4n*bd(h0)[1]>=BigInt(r===1?88:r===2?52:r===3?40:r===4?32:r===5?29:r===6?27:r===7?25:24)*D)throw Error('initial ceiling');
let pmin=D,pmax=-D;
if(contract){const base=r===3?56:r===4?48:r===5?44:r===6?42:r===7?40:39;for(let j=0;j<(r===3?24:r===4?16:r===5?14:r===6?12:r===7?10:9);j++){
 const u=unit((base+j)+'/8',(base+j+1)+'/8');
 const [x,m]=data(u,r), m6=m(6), dm6=prod(x[1],m(6,2)), im6=inv(m6);
 let N=F(0n),DN=F(0n);
 for(let i=2;i<=6;i+=2){let w=scale(x[i],...qq(moment(r,i),[i===4?20n:6n,1n]));N=sum(N,w);DN=sum(DN,scale(w,BigInt(1-i)))}
 const dL=prod(sum(DN,prod(N,prod(dm6,im6))),im6);let dP=scale(dL,-1n);
 for(let k=0;k<6;k++){let p=prod(pw(u,k-7),im6), W=sum(sub(m(k,1),scale(m(k),6n)),prod(m(k),prod(dm6,im6)));dP=sum(dP,prod(prod(c[k],invA),prod(p,W)))}
 let [l,u2]=bd(dP);pmin=min(pmin,l);pmax=max(pmax,u2);
} if(pmin<=0n||2n*pmax>=D)throw Error('higher-row contraction '+String(pmin)+' '+String(pmax))}
let h=h0;for(let i=0;i<(r>=3?12:8);i++)h=phi(h);
let e=unit(r>=4?'-2/4096':r===3?'-3/4096':'-5/'+(r*6561),'0');h=sum(h,e);
const mid=fl(h.l+h.u,2n),g=[...h.g],id=nms.indexOf('h'+r);if(id<0||g[id]!==0n)throw Error('independent height residual');
g[id]=max(mid-h.l,h.u-mid);h=F(h.c+mid,g);

let [p,m]=data(h,r), hh=F(0n),hy=F(0n);
for(let k=0;k<=7;k++){let q=prod(c[k],pw(h,k-7));hh=sum(hh,prod(q,m(k,1)));hy=sum(hy,prod(q,m(k,2)))}
let d=scale(hh,-1n),ell=scale(sub(unit(1),div(hy,d)),BigInt(r));if(bd(ell)[0]<=0n)throw Error('slope');let zero=F(0n);for(let k=0;k<=7;k++)zero=sum(zero,prod(prod(c[k],pw(h,k-6)),m(k)));return {xi:scale(sub(h,z),BigInt(r)),ell,d,p:scale(hy,-BigInt(r)),h,zero,contraction:[String(pmin),String(pmax)]}}
let rows=[row(7),row(8)], d0=F(0n),e0=F(0n),L0=ck(7,0,0);
for(let k=0;k<=6;k++){let c=ck(k,0,0),p=prod(c,pw(z,k-7));L0=sum(L0,p);d0=sum(d0,scale(p,BigInt(7-k)));let c1=sum(ck(k,0,1),scale(c,BigInt(k*(k-1)-42),12n));e0=sum(e0,prod(c1,pw(z,k-6)))}
let A=div(e0,d0);

const [a7,a8]=rows,j7=nms.indexOf('h7'),j8=nms.indexOf('h8'),num0=sub(a8.p,a7.p),den0=sub(a7.d,a8.d),dd=prod(a7.d,a8.d);
const choices=[sub(a8.ell,a7.ell),sum(unit(1),div(sum(prod(num0,a7.d),prod(a7.p,den0)),dd)),sum(unit(1),div(sum(prod(num0,a8.d),prod(a8.p,den0)),dd))];

const JET=Array.from({length:3},()=>[F(0n),F(0n)]); // F=H/h^6, D=-H_h/h^6, P=-H_y/(u h^6).
const U7=unit('1/7'),U8=unit('1/8'),Hu=a8.h,Hl=a7.h,Zp=Array.from({length:8},(_,b)=>pw(z,b));
const hp=new Map(),up=new Map();
function hdd(p){if(hp.has(p))return hp.get(p);let S=F(0n);if(p>0)for(let j=0;j<p;j++)S=sum(S,prod(pw(Hu,p-1-j),pw(Hl,j)));if(p<0){for(let j=0;j< -p;j++)S=sum(S,prod(pw(Hu,-j-1),pw(Hl,p+j)));S=scale(S,-1n);}hp.set(p,S);return S;}
function udd(p){if(up.has(p))return up.get(p);let S=F(0n);for(let j=0;j<p;j++)S=sum(S,prod(pw(U8,p-1-j),pw(U7,j)));up.set(p,S);return S;}
const mo={0:[[0,1,1]],2:[[1,1,6]],4:[[2,1,12],[3,-1,60]],6:[[3,5,72],[4,-1,24],[5,1,126]]};
function accumulate(G,v,p,d){if(p<0)throw Error('u Laurenthood');JET[G][0]=sum(JET[G][0],prod(v,prod(pw(Hl,d),udd(p))));JET[G][1]=sum(JET[G][1],prod(v,prod(pw(U8,p),hdd(d))));}
for(let k=0;k<=7;k++)for(let b=0;b<=k;b+=2)for(let j=0;j<jData.polys[k].length;j++)for(const [s,n,d] of mo[b]){
 const a=k-b,e=s+j,W=scale(ck(k,0,j),C(k,b)*BigInt(n),BigInt(d)); 
 accumulate(0,prod(W,Zp[b]),e,a-6);
 if(a)accumulate(1,scale(prod(W,Zp[b]),-BigInt(a)),e,a-7);
 if(b)accumulate(2,scale(prod(W,Zp[b-1]),-BigInt(b)),e-1,a-6);
}
const [J,K]=JET[0],[Du,Dh]=JET[1],[Pu,Ph]=JET[2],KK=scale(K,-1n),branchPositive=bd(KK);
if(branchPositive[0]<=0n)throw Error('strict negative divided physical residual K: '+JSON.stringify(out(K)));
const central=sub(prod(a7.d,sub(prod(Pu,K),prod(Ph,J))),prod(a7.p,sub(prod(Du,K),prod(Dh,J))));
const ddb=sum(unit(1),div(central,scale(prod(dd,KK),56n)));
choices.push(ddb);

function best(X){
 let Z=X;
 for(const [G,i] of [[a7.zero,j7],[a8.zero,j8]]) if(G.g[i]!==0n)Z=sub(Z,scale(G,Z.g[i],G.g[i]));
 let u=min(bd(X)[1],bd(Z)[1]);
 for(const Y of [X,Z]){for(let p=-640;p<=640;p+=16)u=min(u,bd(sub(Y,scale(L0,BigInt(p),32n)))[1]);for(let i=0;i<nms.length;i++)if(L0.g[i]!==0n)u=min(u,bd(sub(Y,scale(L0,Y.g[i],L0.g[i])))[1]);}
 return String(u);
}
function choose(arr){return arr.map(x=>BigInt(best(x))).reduce(min).toString();}
const boundUpper=choose(choices),boundNegative=choose(choices.map(x=>scale(x,-1n)));
const gap=sub(a7.xi,a8.xi),lim=x=>best(x),gapChoices=[gap,sum(sub(z,a7.h),div(J,scale(KK,7n)))],gapConductors=[];
function rawJet(lo,hi,uForH,want){
 const powers=new Map();let ans=F(0n);function heightD(n){if(powers.has(n))return powers.get(n);
  let a=F(0n);if(n>0)for(let j=0;j<n;j++)a=sum(a,prod(pw(hi,n-1-j),pw(lo,j)));if(n<0){for(let j=0;j< -n;j++)a=sum(a,prod(pw(hi,-1-j),pw(lo,n+j)));a=scale(a,-1n);}powers.set(n,a);return a;}
 for(let k=0;k<=7;k++)for(let b=0;b<=k;b+=2)for(let j=0;j<jData.polys[k].length;j++)for(const [s,n,d] of mo[b]){
  const e=s+j,h=k-b-6,W=scale(ck(k,0,j),C(k,b)*BigInt(n),BigInt(d));
  ans=sum(ans,prod(prod(W,Zp[b]),want==='u'?prod(pw(lo,h),udd(e)):prod(pw(uForH,e),heightD(h))));
 }
 return ans;
}
const v7=sub(a7.h,scale(a7.xi,1n,56n)),v8=sum(a8.h,scale(a8.xi,1n,56n));
const km1=rawJet(a7.h,v7,U8,'h'),km2=rawJet(v7,a8.h,U8,'h');
const kn1=rawJet(a7.h,v8,U7,'h'),kn2=rawJet(v8,a8.h,U8,'h'),Jn=rawJet(v8,v8,U8,'u');
const negM=scale(km2,-1n),negN=scale(kn1,-1n);
for(const [den,ii,bb,n] of [[negM,J,prod(a7.xi,km1),7n],[negN,Jn,prod(a8.xi,kn2),8n]]) {
 gapConductors.push(out(den));if(bd(den)[0]>0n)gapChoices.push(div(sum(ii,bb),scale(den,n)));
}
const chosenG=choose(gapChoices),chosenN=choose(gapChoices.map(x=>scale(x,-1n))),de=rows.map(o=>lim(sub(A,o.xi))),du=rows.map(o=>lim(sub(o.xi,A)));
const el=rows.map(o=>lim(scale(o.ell,-1n))),eu=rows.map(o=>lim(o.ell));

const da=sub(a7.xi,A),db=sub(a8.xi,A),baseS=[sub(prod(a7.ell,da),prod(a8.ell,db))],baseN=[];
const Ua=sub(prod(a7.xi,d0),e0),Ub=sub(prod(a8.xi,d0),e0),mu=unit('7/50');
for(const q of choices)for(const g of gapChoices){
 baseS.push(sub(prod(a7.ell,g),prod(q,db)),sub(prod(a8.ell,g),prod(q,da)));
 baseN.push(sum(prod(d0,mu),sub(prod(prod(a7.ell,g),d0),prod(q,Ub))),sum(prod(d0,mu),sub(prod(prod(a8.ell,g),d0),prod(q,Ua))));
}
baseN.push(sum(prod(d0,mu),sub(prod(a7.ell,Ua),prod(a8.ell,Ub))));
const U=S=>S.map(best).reduce((a,b)=>BigInt(a)<BigInt(b)?a:b);
const t0={upper:U(baseS),residual:U(baseN),D0:out(d0),forms:[baseS.length,baseN.length]};
return {t0,z:[lo,hi],branch,el,eu,de,du,compare:[[boundUpper,boundNegative,chosenG,chosenN]],contraction:rows.map(o=>o.contraction),negK:out(KK),gapConductors,gapRaw:gapChoices.map(x=>String(bd(x)[1])),gapProjected:gapChoices.map(best),normalization:"F=H/h^6; D=-H_h/h^6; P=-H_y/(u h^6)",raw:choices.map(x=>String(bd(x)[1])),projUp:choices.map(best),projNeg:choices.map(x=>best(scale(x,-1n))),denominators:rows.map(x=>out(x.d))};}

return range.map(x=>{try{return solve(...x)}catch(e){return {z:x,error:String(e)}}})}

const BASE=1n<<92n, as=x=>BigInt(x), min=(a,b)=>a<b?a:b,zeroMax=a=>a>0n?a:0n;
function productProof(r){
 const e7=as(r.eu[0]),e8=as(r.eu[1]),l8=-as(r.el[1]),d7=-as(r.de[0]),d8=-as(r.de[1]),s=-as(r.compare[0][1]),G=zeroMax(as(r.compare[0][2]));
 assert([e7,e8,l8,d7,d8,s].every(x=>x>0n),'signed fixed-entry prerequisites');
 const W=[e7*G-s*d8,e8*G-s*d7,e7*as(r.du[0])-l8*d8];const U=W.reduce(min);
 return {variants:W.map(String),bound:U.toString(),pass:50n*U<-7n*BASE*BASE};
}
const leaves=[];
for(const o of verified){
 const native=o.mode==='contract'&&o.r, normal=['contractg','contracth'].includes(o.mode)&&['active','empty'].includes(o.event);
 const compound=o.mode.startsWith('contractA6')&&o.event==='activeComposite';
 assert(native||normal||compound,'every packed input row must be typed accepted');
 const ix=o.i,depth=native?0:o.depth,k=native?0:o.k,mask=native?15:o.mask,tuple=native?[...o.r.z,o.r.branch]:o.tuple;
 function add(leaf,child,r,anchor){const key=[ix,depth,k,child];leaves.push({key,tuple,mask,anchor,empty:leaf==='empty',product:leaf==='empty'?null:productProof(r)});}
 if(compound)for(let j=0;j<2;j++){const c=o.children[j];add(c.event==='empty'?'empty':'active',j,c.r,c.box);}
 else add(o.event==='empty'?'empty':'active',-1,native?o.r:o.result,null);
}
const todo=leaves.filter(x=>!x.empty&&!x.product.pass);
const plan={type:'hybridPlan',allNodes:leaves.length,empty:leaves.filter(x=>x.empty).length,productPass:leaves.filter(x=>x.product?.pass).length,todo:todo.length};
console.log(JSON.stringify(plan));

if(p[2]==='verify'){
 assert(p.length>=4,'typed paired stdout files required');
 const seen=new Set(),rows2=[],D=1n<<92n, rat=s=>s.split('/').map(BigInt);
 function eq(a,b){const[x,y]=rat(a),[z,w]=rat(b);assert(y>0n&&w>0n);assert.equal(x*w,z*y);}
 function val(s){const[a,b]=rat(s);assert.equal(b,D);return a;}
 function upper(r,g){
  assert(!r.error,JSON.stringify(r));assert.deepEqual([...r.z,r.branch],g.innerTuple);
  assert.equal(r.normalization,'F=H/h^6; D=-H_h/h^6; P=-H_y/(u h^6)');
  assert(val(r.negK[0])>0n);assert.equal(r.denominators.length,2);for(const [lo]of r.denominators)assert(val(lo)>0n);
  assert.equal(r.contraction.length,2);for(const [lo,hi]of r.contraction)assert(BigInt(lo)>0n&&BigInt(lo)<=BigInt(hi)&&2n*BigInt(hi)<D);
  assert.deepEqual(r.t0.forms,[33,33]);const m=BigInt(r.t0.upper),v=BigInt(r.t0.residual),[dl,du]=r.t0.D0.map(val);
  assert(dl>0n&&du>=dl);assert(50n*m<-7n*D||v<0n,'strict original t0 margin');
  return {upper:r.t0.upper,residual:r.t0.residual,D0:r.t0.D0};
 }
 for(const file of p.slice(3))for(const line of fs.readFileSync(file,'utf8').split('\n')){
  if(!line.trim())continue;let o=JSON.parse(line),wholePilot=o.i===27&&!o.type&&o.r?.t0;
  if(wholePilot){const ord=todo.findIndex(x=>x.key[0]===27&&x.key[1]===0&&x.key[2]===0&&x.key[3]===-1);assert.equal(ord,48);o={...o,ord,key:todo[ord].key,type:'hybridPaired',event:'active',anchor:null,mask:15};}
  if(!o.type?.startsWith('hybridPaired')||!['active','empty','activeComposite'].includes(o.event))continue;
  const ord=o.ord;assert(Number.isInteger(ord)&&0<=ord&&ord<todo.length&&!seen.has(ord));const x=todo[ord];seen.add(ord);
  assert.deepEqual(o.key,x.key);assert.deepEqual(o.tuple,x.tuple);if(o.anchor!==undefined)assert.deepEqual(o.anchor,x.anchor);if(o.mask!==undefined)assert.equal(o.mask,x.mask);
  const g=hybridConditionGeometry(inp,x.tuple,x.anchor);
  if(o.event==='activeComposite'){
   assert.deepEqual(o.base,g);assert(!g.empty);assert.equal(o.children.length,2);
   const [l,h]=g.A6,[a,b]=rat(l),[c,d]=rat(h);assert(a*d<b*c);const mid=(a*d+b*c)+'/'+(2n*b*d),cut=[[l,mid],[mid,h]],scores=[];
   for(let k=0;k<2;k++){const y=o.children[k];eq(y.A6[0],cut[k][0]);eq(y.A6[1],cut[k][1]);const q=hybridConditionGeometry(inp,x.tuple,y.A6);assert.deepEqual(y.g,q);if(q.empty){assert.equal(y.event,'empty');scores.push(null);}else{assert.equal(y.event,'active');scores.push(upper(y.r,q));}}
   rows2.push({ord,key:x.key,type:'split',scores});
  }else{
   assert.deepEqual(o.geometry,g);assert.equal(g.empty,o.event==='empty');rows2.push({ord,key:x.key,type:o.event,scores:g.empty?[]:[upper(o.r,g)]});
  }
 }
 rows2.sort((a,b)=>a.ord-b.ord);for(const x of rows2)console.log(JSON.stringify(x));
 const missing=todo.flatMap((x,j)=>seen.has(j)?[]:[{ord:j,key:x.key}]);
 console.log(JSON.stringify({type:'hybridCoverage',paired:seen.size,required:todo.length,missing}));
 assert.equal(missing.length,0,'missing t0 margin receipt obligations');
}else if(p[2]==='plan'){
 assert.equal(p.length,3);for(let j=0;j<todo.length;j++)console.log(JSON.stringify({ord:j,...todo[j]}));
}else{
 assert(['prove','proveRepair'].includes(p[2]));assert.equal(p.length,5);const a=Number(p[3]),b=Number(p[4]);assert(Number.isInteger(a)&&Number.isInteger(b)&&0<=a&&a<b&&b<=todo.length&&b-a<=8,'at most eight actual paired leaves');const start=Date.now();

 let repairs=0,objectives=0;
 function evaluate(g){
  assert(++objectives<=10&&Date.now()-start<22000,'combined actual objective cap');
  const r=minima(inp,[g.innerTuple],true,g)[0];if(r.error)return {r,ok:false,error:r.error};
  assert.deepEqual([...r.z,r.branch],g.innerTuple);
  const [d,q]=r.t0.D0[0].split('/').map(BigInt);assert(q===BASE&&d>0n);
  return {r,ok:50n*BigInt(r.t0.upper)<-7n*BASE||BigInt(r.t0.residual)<0n};
 }
 for(let j=a;j<b;j++){
  assert(Date.now()-start<22000,'proof batch internal cap');
  const x=todo[j],g=hybridConditionGeometry(inp,x.tuple,x.anchor),log={type:'hybridPaired',ord:j,key:x.key,tuple:x.tuple,anchor:x.anchor,mask:x.mask,geometry:g};
  if(g.empty){console.log(JSON.stringify({...log,event:'empty'}));continue;}
  const p0=evaluate(g);
  if(p0.error){console.log(JSON.stringify({...log,event:'nonpass',error:p0.error}));throw Error('first physical-root nonpass; no fallback');}
  console.log(JSON.stringify({...log,event:p0.ok?'active':'nonpass',r:p0.r}));
  if(p0.ok)continue;
  assert(p[2]==='proveRepair'&&repairs===0,'first remaining limiting-margin nonpass or split budget exhausted');
  repairs++;
  const [p0a,p0b]=g.A6[0].split('/').map(BigInt),[p1a,p1b]=g.A6[1].split('/').map(BigInt);
  assert(p0a*p1b<p1a*p0b,'A6 interval may not be split');
  const m=(p0a*p1b+p1a*p0b)+'/'+(2n*p0b*p1b),children=[];
  for(const a6 of [[g.A6[0],m],[m,g.A6[1]]]){
   assert(Date.now()-start<22000,'child deadline');
   const child=hybridConditionGeometry(inp,x.tuple,a6);
   if(child.empty){children.push({A6:a6,g:child,event:'empty'});continue;}
   const q=evaluate(child);children.push({A6:a6,g:child,r:q.r,event:q.ok?'active':'nonpass',error:q.error});
   if(!q.ok){console.log(JSON.stringify({...log,type:'hybridPairedRepair',event:'incomplete',base:g,children}));throw Error('first A6 child nonpass; no further subdivision');}
  }
  assert.equal(children.length,2);
  console.log(JSON.stringify({...log,type:'hybridPairedRepair',event:'activeComposite',base:g,children}));
 }

 console.log(JSON.stringify({type:'hybridBatch',start:a,stop:b,total:todo.length,objectives,repairs}));
}
