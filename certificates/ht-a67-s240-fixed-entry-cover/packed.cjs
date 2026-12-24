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
const p=process.argv.slice(2);assert.equal(p.length,2,'OLD ALIGNED, receipt JSONL base64 on stdin');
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
const exactPayload=chunks.join('');assert.equal(exactPayload.length,567894);assert.equal(exactPayload.split('\n').length,76);
for(const line of exactPayload.split('\n')){

 if(!line.trim())continue;const o=JSON.parse(line);

 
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
rows.sort((a,b)=>a.i-b.i||a.mask-b.mask);for(const r of rows)console.log(JSON.stringify(r));
console.log(JSON.stringify({coverage:'256 dyadic interior quarters',active:rows.filter(x=>x.event==='active'||x.event==='activeComposite').length,empty:rows.filter(x=>x.event==='empty').length}));
