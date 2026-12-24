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
const p=process.argv.slice(2);assert.equal(p.length,4);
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

function minima(srcs,range,contract,conditioning){
const [old,j]=srcs.map(JSON.parse), jData=j, D=1n<<92n, nms=[...Object.keys(j.variables).sort(),...Array.from({length:36},(_,i)=>'e'+i),'z','h6','h7'];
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
let rows=[row(6),row(7)], d0=F(0n),e0=F(0n),L0=ck(7,0,0);
for(let k=0;k<=6;k++){let c=ck(k,0,0),p=prod(c,pw(z,k-7));L0=sum(L0,p);d0=sum(d0,scale(p,BigInt(7-k)));let c1=sum(ck(k,0,1),scale(c,BigInt(k*(k-1)-42),12n));e0=sum(e0,prod(c1,pw(z,k-6)))}
let A=div(e0,d0);

const [a7,a8]=rows,j7=nms.indexOf('h6'),j8=nms.indexOf('h7'),num0=sub(a8.p,a7.p),den0=sub(a7.d,a8.d),dd=prod(a7.d,a8.d);
const choices=[sub(a8.ell,a7.ell),sum(unit(1),div(sum(prod(num0,a7.d),prod(a7.p,den0)),dd)),sum(unit(1),div(sum(prod(num0,a8.d),prod(a8.p,den0)),dd))];

const JET=Array.from({length:3},()=>[F(0n),F(0n)]); // F=H/h^6, D=-H_h/h^6, P=-H_y/(u h^6).
const U7=unit('1/6'),U8=unit('1/7'),Hu=a8.h,Hl=a7.h,Zp=Array.from({length:8},(_,b)=>pw(z,b));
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
const ddb=sum(unit(1),div(central,scale(prod(dd,KK),42n)));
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
const gap=sub(a7.xi,a8.xi),lim=x=>best(x),gapChoices=[gap,sum(sub(z,a7.h),div(J,scale(KK,6n)))],gapConductors=[];
function rawJet(lo,hi,uForH,want){
 const powers=new Map();let ans=F(0n);function heightD(n){if(powers.has(n))return powers.get(n);
  let a=F(0n);if(n>0)for(let j=0;j<n;j++)a=sum(a,prod(pw(hi,n-1-j),pw(lo,j)));if(n<0){for(let j=0;j< -n;j++)a=sum(a,prod(pw(hi,-1-j),pw(lo,n+j)));a=scale(a,-1n);}powers.set(n,a);return a;}
 for(let k=0;k<=7;k++)for(let b=0;b<=k;b+=2)for(let j=0;j<jData.polys[k].length;j++)for(const [s,n,d] of mo[b]){
  const e=s+j,h=k-b-6,W=scale(ck(k,0,j),C(k,b)*BigInt(n),BigInt(d));
  ans=sum(ans,prod(prod(W,Zp[b]),want==='u'?prod(pw(lo,h),udd(e)):prod(pw(uForH,e),heightD(h))));
 }
 return ans;
}
const v7=sub(a7.h,scale(a7.xi,1n,42n)),v8=sum(a8.h,scale(a8.xi,1n,42n));
const km1=rawJet(a7.h,v7,U8,'h'),km2=rawJet(v7,a8.h,U8,'h');
const kn1=rawJet(a7.h,v8,U7,'h'),kn2=rawJet(v8,a8.h,U8,'h'),Jn=rawJet(v8,v8,U8,'u');
const negM=scale(km2,-1n),negN=scale(kn1,-1n);
for(const [den,ii,bb,n] of [[negM,J,prod(a7.xi,km1),6n],[negN,Jn,prod(a8.xi,kn2),7n]]) {
 gapConductors.push(out(den));if(bd(den)[0]>0n)gapChoices.push(div(sum(ii,bb),scale(den,n)));
}
const chosenG=choose(gapChoices),chosenN=choose(gapChoices.map(x=>scale(x,-1n))),de=rows.map(o=>lim(sub(A,o.xi))),du=rows.map(o=>lim(sub(o.xi,A)));
const el=rows.map(o=>lim(scale(o.ell,-1n))),eu=rows.map(o=>lim(o.ell));

const da=sub(a7.xi,A),db=sub(a8.xi,A),baseS=[sub(prod(a7.ell,da),prod(a8.ell,db))],baseN=[];
const Ua=sub(prod(a7.xi,d0),e0),Ub=sub(prod(a8.xi,d0),e0),mu=unit('3/20');
for(const q of choices)for(const g of gapChoices){
 baseS.push(sub(prod(a7.ell,g),prod(q,db)),sub(prod(a8.ell,g),prod(q,da)));
 baseN.push(sum(prod(d0,mu),sub(prod(prod(a7.ell,g),d0),prod(q,Ub))),sum(prod(d0,mu),sub(prod(prod(a8.ell,g),d0),prod(q,Ua))));
}
baseN.push(sum(prod(d0,mu),sub(prod(a7.ell,Ua),prod(a8.ell,Ub))));
const U=S=>S.map(best).reduce((a,b)=>BigInt(a)<BigInt(b)?a:b);
const t0={upper:U(baseS),residual:U(baseN),D0:out(d0),forms:[baseS.length,baseN.length]};
return {t0,z:[lo,hi],branch,el,eu,de,du,compare:[[boundUpper,boundNegative,chosenG,chosenN]],contraction:rows.map(o=>o.contraction),negK:out(KK),gapConductors,gapRaw:gapChoices.map(x=>String(bd(x)[1])),gapProjected:gapChoices.map(best),normalization:"F=H/h^6; D=-H_h/h^6; P=-H_y/(u h^6)",raw:choices.map(x=>String(bd(x)[1])),projUp:choices.map(best),projNeg:choices.map(x=>best(scale(x,-1n))),denominators:rows.map(x=>out(x.d))};}

return range.map(x=>{try{return solve(...x)}catch(e){return {z:x,error:String(e)}}})}
const D=1n<<92n;
const lt=(x,a,b)=>BigInt(x)*BigInt(b)<BigInt(a)*D;
function check(v){
 return Object.entries({de0:lt(v.de[0],-81,100),de1:lt(v.de[1],-73,100),du0:lt(v.du[0],101,100),du1:lt(v.du[1],92,100),el0:lt(v.el[0],-287417,40000),el1:lt(v.el[1],-330217,40000),eu0:lt(v.eu[0],290183,40000),eu1:lt(v.eu[1],333383,40000),contrastU:lt(v.compare[0][0],43566,40000),contrastL:lt(v.compare[0][1],-42034,40000),gapU:lt(v.compare[0][2],102,1000)}).filter(([,b])=>!b).map(([k])=>k);
}
const items=[{"i":45,"j":null,"k":null,"u":"-1135251889075770359260066707","anchor":null},{"i":29,"j":null,"k":null,"u":"-1138120588359637575858866606","anchor":null},{"i":41,"j":1,"k":null,"u":"-1144560658435957424573342279","anchor":["31052444940277433696272659368152032096016256724717356021485259726558845045220342288373864464384/2873900829978453876904203514191389104975647172233275642767380074821452469570109440000000000000","431801715534946124407588138241/39614081257132168796771975168"]},{"i":39,"j":1,"k":null,"u":"-1148933938901143037975595527","anchor":["5608109636669117625314953652482973955133976234620713407915370876515224699060264234687213022832234594304/519539166367944522117099886558959838886204098189060736134900465149565780239358409415065600000000000000","431801715534946124407588138241/39614081257132168796771975168"]},{"i":32,"j":null,"k":1,"u":"-1151328104513705532326554724","anchor":["1147759699304619670611035228343861619720112822141983481049745218090692318676688233235293411158567944192/106065346390193145952196659959214873084698003082795208914202761796921848482359113311846400000000000000","431801715534946124407588138241/39614081257132168796771975168"]},{"i":37,"j":1,"k":null,"u":"-1151969051220806052238684051","anchor":["302902863480604289713812011629215411132188386139858468912038849998732926553578813865242460667309457408/28088688985896378822252155159927001464833785280282597431440232142173930322161154234777600000000000000","431801715534946124407588138241/39614081257132168796771975168"]},{"i":10,"j":null,"k":null,"u":"-1153285528006259771779834752","anchor":null},{"i":16,"j":0,"k":null,"u":"-1158938689844254956798844733","anchor":["421153506726416940709443111759/39614081257132168796771975168","262215067832914081282061708709131062888219777204411288071831749603042993770803234641057465169069735936/24438800925361952931748718656976844150391041966044412234004947937618381853257680447078400000000000000"]},{"i":20,"j":1,"k":null,"u":"-1162237767667967045160452936","anchor":["501004386724662271545210798061370892353518369233258359180757870335906778677446524285826891776/46599705869718615987699234149032038619479988187469122405998769911493252926668800000000000000","6394042434965589792782475888793327932296673936928353617718024207/588170978486705994069214766727914595790923549900800000000000000"]},{"i":43,"j":null,"k":1,"u":"-1167894770846359588783136345","anchor":["40242698051626375394534280842843769129875444489219159879430024754112971462735668613343876521740155748352/3720811920565888547403689165782989197041687155484783502873243841412444199677170866664243200000000000000","431801715534946124407588138241/39614081257132168796771975168"]},{"i":35,"j":1,"k":null,"u":"-1168322479353702145501447147","anchor":["127834348922946073117224054723329492513694716882501101700405699808225804322323812577181696/11864511476222247317643259268277163416959092549285128152182724530096784277504000000000000","431801715534946124407588138241/39614081257132168796771975168"]},{"i":63,"j":1,"k":null,"u":"-1168439239095521494395044199","anchor":["11967633285440735365003481617467903071218988260207812936941240245763316518839870570889216/1112297950895835686029055556400984070339914926495480764267130424696573526016000000000000","152849334781755536933786773392824481539172831423731573856037/14039173894706647652726903583356465966015840256000000000000"]},{"i":18,"j":0,"k":null,"u":"-1169857425951383285803354444","anchor":["421153506726416940709443111759/39614081257132168796771975168","33993799202962242248660666363230450760357242436114279214567527147141109772858275761229490843671481810944/3165056054706015967621473118563700108755549602073790785697173309914804053996809386511564800000000000000"]},{"i":20,"j":0,"k":null,"u":"-1180301763138743793121818671","anchor":["421153506726416940709443111759/39614081257132168796771975168","501004386724662271545210798061370892353518369233258359180757870335906778677446524285826891776/46599705869718615987699234149032038619479988187469122405998769911493252926668800000000000000"]},{"i":22,"j":0,"k":null,"u":"-1187505199491983072687689419","anchor":["3127462147726509823014593531381594580742342407056317707013058209/294085489243352997034607383363957297895461774950400000000000000","258892644041395313846481379705066893680902748554737622992539507485467042771388725943559093895130924354751102271184968246886400000000000000/24052418416936945504936706360689884095131907221548491240516533548510166644554591476868280298900091900904079360000000000000000000000000000"]}], a=Number(p[2]),b=Number(p[3]);assert(Number.isInteger(a)&&Number.isInteger(b)&&0<=a&&a<b&&b<=items.length&&b-a<=3);
let calls=0;const start=Date.now();
function run(g){assert(++calls<=9&&Date.now()-start<23000,'bounded repair');const v=minima(inp,[g.innerTuple],true,g)[0];assert(!v.error,JSON.stringify(v));return v;}
for(const item of items.slice(a,b)){
 const {i,j,k,u,anchor}=item,x=[...Z[Math.floor(i/2)],i%2],g=hybridConditionGeometry(inp,x,anchor);assert(!g.empty);
 const old=run(g);assert.equal(old.t0.upper,u);assert.deepEqual(check(old),[]);
 const [lo,hi]=g.A6,[an,ad]=lo.split('/').map(BigInt),[bn,bd]=hi.split('/').map(BigInt);assert(an*bd<bn*ad);const m=(an*bd+bn*ad)+'/'+(2n*ad*bd),result=[];
 for(const childAnchor of [[lo,m],[m,hi]]){
  const child=hybridConditionGeometry(inp,x,childAnchor);
  if(child.empty){result.push({event:'empty',childAnchor,child});continue;}
  const v=run(child),ok=BigInt(v.t0.upper)*100n<-24n*D&&check(v).length===0;
  result.push({event:ok?'active':'nonpass',childAnchor,v});
  if(!ok){console.log(JSON.stringify({i,j,k,anchor,priorA6:g.A6,event:'nonpass',result}));process.exit(3);}
 }
 console.log(JSON.stringify({i,j,k,anchor,priorA6:g.A6,event:'repaired',result}));
}console.log(JSON.stringify({a,b,calls}));