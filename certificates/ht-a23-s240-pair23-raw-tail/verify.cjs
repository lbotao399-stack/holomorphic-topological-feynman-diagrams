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

const fs=require('node:fs'),crypto=require('node:crypto'),assert=require('node:assert/strict');
const p=process.argv.slice(2);assert.equal(p.length,5,'OLD ALIGNED ENTRY23.jsonl LOW2.jsonl VERIFIED_PAIR34_STDOUT');
const sha=['9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04','02822b98d1db0d10f38b2fb90013332943bc82a1099b000534e529a751d43bef'];
const inp=p.slice(0,2).map((f,i)=>{const b=fs.readFileSync(f);assert.equal(crypto.createHash('sha256').update(b).digest('hex'),sha[i]);return b.toString('utf8');});
const Z=[["363151/100000","363874/100000"],["363874/100000","364597/100000"],["364597/100000","365320/100000"],["365320/100000","366043/100000"],["366043/100000","366766/100000"],["366766/100000","367489/100000"],["367489/100000","368212/100000"],["368212/100000","368935/100000"],["368935/100000","369658/100000"],["369658/100000","370381/100000"],["370381/100000","371104/100000"],["371104/100000","371827/100000"],["371827/100000","372550/100000"],["372550/100000","373273/100000"],["373273/100000","373996/100000"],["373996/100000","374719/100000"],["374719/100000","375400/100000"],["377700/100000","378334/100000"],["378334/100000","379057/100000"],["379057/100000","379780/100000"],["379780/100000","380503/100000"],["380503/100000","381226/100000"],["381226/100000","381949/100000"],["381949/100000","382672/100000"],["382672/100000","383395/100000"],["383395/100000","384118/100000"],["384118/100000","384841/100000"],["384841/100000","385564/100000"],["385564/100000","386287/100000"],["3754/1000","376165/100000"],["376165/100000","376888/100000"],["376888/100000","3777/1000"]],q=Z.flatMap(a=>[[...a,0],[...a,1]]),B=1n<<92n, masks=Array(64).fill(0), rows=[];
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

const D=1n<<92n;
const lt=(x,a,b)=>BigInt(x)*BigInt(b)<BigInt(a)*D;
function check(v){
 const [lU,lN,G,nG]=v.compare[0];return Object.entries({
  gapL:lt(nG,-15,1000),de0:lt(v.de[0],-25,100),du0:lt(v.du[0],164,100),
  el0:lt(v.el[0],-104217,40000),eu0:lt(v.eu[0],111783,40000),
  contrastU:lt(lU,53566,40000),contrastL:lt(lN,-41234,40000),gapU:lt(G,300,1000),
  t0:5n*BigInt(v.t0.upper)<-4n*D||BigInt(v.t0.residual)<0n
 }).filter(([,b])=>!b).map(([k])=>k);
}

function lines(p){return fs.readFileSync(p,'utf8').trimEnd().split('\n').map(JSON.parse);}
const row6=fs.readFileSync(p[4]);assert.equal(crypto.createHash('sha256').update(row6).digest('hex'),'b53e135597f6f077e5e34714d5cdfdd0d7c306b3ff5728de7e0ac95b363479b5');const row6Audit=JSON.parse(row6);assert.equal(row6Audit.entryOrigins,64);assert.equal(row6Audit.low3Cells,64);
const entry=lines(p[2]).sort((a,b)=>a.i-b.i), low=lines(p[3]).sort((a,b)=>a.i-b.i);
assert.equal(entry.length,64);assert.equal(low.length,64);
const rat=s=>s.split('/').map(BigInt),eq=(x,y)=>{const [a,b]=rat(x),[c,d]=rat(y);return b>0n&&d>0n&&a*d===b*c};
const key=(x,y)=>x[2]===y[2]&&eq(x[0],y[0])&&eq(x[1],y[1]);
const windows=Z.map(q=>q.map(s=>{const [a,b]=rat(s);assert.equal(a*100000n%b,0n);return a*100000n/b;})).sort((x,y)=>x[0]<y[0]?-1:1);
let k=363151n;for(const [a,b] of windows){assert(a===k&&b>a);k=b;}assert.equal(k,386287n);
let direct=0,empty=0,split=0,children=0,minD=4n*D,upper=-4n*D,curv=0n;
function score(v,g){
 assert.deepEqual([...v.z,v.branch],g.innerTuple);
 assert.deepEqual(check(v),[]);
 assert(v.contraction.every(([a,b],j)=>BigInt(a)>0n&&BigInt(j===0?3:2)*BigInt(b)<D));
 const [n,q]=rat(v.t0.D0[0]);assert(q===D&&n>0n);assert.deepEqual(v.t0.forms,[33,33]);
 assert(1000n*BigInt(v.t0.upper)<-837n*D);assert(lt(v.compare[0][2],235,1000)&&lt(v.compare[0][3],-169,1000));
 if(BigInt(v.t0.upper)>upper)upper=BigInt(v.t0.upper);if(n<minD)minD=n;
}
for(let i=0;i<64;i++){
 const x=[...Z[Math.floor(i/2)],i%2],r=entry[i],c=low[i];assert.equal(r.i,i);assert.equal(c.i,i);assert(key(r.x,x)&&key([...c.r.z,c.r.branch],x));
 const bo=BigInt(c.r.QC[0]);assert(bo>=0n&&50n*bo<31n*D);const [dn,dq]=rat(c.r.den[0][0]);assert(dq===D&&dn>D);if(bo>curv)curv=bo;
 const g=hybridConditionGeometry(inp,x,null);
 if(r.event==='empty'){assert.equal(g.empty,true);assert.deepEqual(r.g,g);empty++;continue;}
 assert.equal(g.empty,false);
 if(r.event==='active'){score(r.v,g);direct++;continue;}
 assert.equal(r.event,'composite');assert.equal(r.children.length,2);assert(r.parentA6.every((a,j)=>eq(a,g.A6[j])));
 const [a,b]=g.A6,[an,ad]=rat(a),[bn,bd]=rat(b);assert(an*bd<bn*ad);
 const m=(an*bd+bn*ad)+'/'+(2n*ad*bd);
 for(let j=0;j<2;j++){
  const child=r.children[j],anchor=j===0?[a,m]:[m,b];assert(child.anchor.every((a,h)=>eq(a,anchor[h])));
  const gc=hybridConditionGeometry(inp,x,anchor);if(gc.empty){assert.equal(child.event,'empty');if(child.child)assert.deepEqual(child.child,gc);continue;}
  assert.equal(child.event,'active');assert.deepEqual(child.bad,[]);score(child.v,gc);children++;
 }
 split++;
}
assert.equal(direct,48);assert.equal(empty,16);assert.equal(split,0);assert.equal(children,0);
assert.equal(upper,-4147717069365685614233958286n);assert.equal(curv,1385250711881324983606359390n);assert(1000n*upper<-837n*D);
console.log(JSON.stringify({entryOrigins:64,direct,empty,split,children,limitingLeaves:direct+children,low2Cells:64,row3VerifiedWitness:true,limitingUpper:String(upper),minD0:String(minD),curvatureUpper:String(curv),den:String(D)}));
