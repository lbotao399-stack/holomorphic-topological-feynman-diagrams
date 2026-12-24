const fs=require('node:fs'), crypto=require('node:crypto'), assert=require('node:assert/strict');
const p=process.argv.slice(2);assert.equal(p.length,2,'usage: node replay.cjs OLD.json ALIGNED.json');
const srcs=p.map(f=>fs.readFileSync(f));
const sha=[
'9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04',
'02822b98d1db0d10f38b2fb90013332943bc82a1099b000534e529a751d43bef'];
srcs.forEach((v,i)=>assert.equal(crypto.createHash('sha256').update(v).digest('hex'),sha[i]));
function replay(srcs,range){
const [old,j]=srcs.map(JSON.parse), D=1n<<92n, nms=[...Object.keys(j.variables).sort(),...Array.from({length:36},(_,i)=>'e'+i),'z'];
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
function solve(lo,hi,branch){if(branch!==undefined){let a=rat(j.variables.A7[0]),b=rat(j.variables.A7[1]),m=qq(plus(a,b),[1n,2n]).join('/');V.A7=branch===0?unit(j.variables.A7[0],m,'A7'):unit(m,j.variables.A7[1],'A7')};const a=scale(ck(7,0,0),-1n), invA=inv(a);
let z=unit(lo,hi,'z');
if(bd(z)[0]<=0n||bd(z)[1]>=4n*D||100n*bd(a)[0]<=285n*D||100n*bd(a)[1]>=296n*D)throw Error('contraction chart');const l0=Array.from({length:7},(_,k)=>prod(ck(k,0,0),pw(z,k-7))).reduce(sum,ck(7,0,0));function correctedLower(x){let b=bd(x)[0];for(let i=-8;i<=8;i++){let q=bd(sub(x,scale(l0,BigInt(i),4n)))[0];b=max(b,q)}return b} function data(h,r){let x=div(z,h),p=Array.from({length:8},(_,i)=>pw(x,i)); const m=(k,i,mode)=>scale(p[mode===2?i-1:i],...qq(moment(r,i),[C(k,i)*BigInt(mode===1?k-i:mode===2?i:1),1n]));const mk=(k,mode=0)=>{let u=F(0n);for(let i=mode===2?2:0;i<=k;i+=2)u=sum(u,m(k,i,mode));return u};return [p,mk]}
function row(r){let c=Array.from({length:8},(_,k)=>ck(k,r,0)),h0=prod(c[6],invA);
function phi(h){let [p,m]=data(h,r), corr=F(0n);for(let i=2;i<=6;i+=2)corr=sum(corr,scale(p[i],...qq(moment(r,i),[i===4?20n:6n,1n])));corr=prod(h,corr);let d=F(0n);
for(let k=0;k<6;k++)d=sum(d,prod(c[k],prod(pw(h,k-6),m(k))));
return sum(h0,div(sub(prod(d,invA),corr),m(6)))}
const floor=unit(r===1?'16':'99/10'), cap=unit(r===1?'87/5':'21/2'); const highResidual=sub(phi(cap),cap), lowResidual=sub(phi(floor),floor); if(correctedLower(lowResidual)<=0n||bd(highResidual)[1]>=0n||bd(sub(h0,cap))[0]<=0n||bd(sub(h0,floor))[1]*BigInt(r)>=5n*D)throw Error('physical faces row '+r+' '+JSON.stringify([out(lowResidual),out(highResidual),out(h0)])); if(bd(h0)[1]>=BigInt(r===1?22:13)*D)throw Error('initial ceiling');let h=h0;for(let i=0;i<8;i++)h=phi(h);
let e=unit('-5/'+(r*6561),'0');h=sum(h,e);
let [p,m]=data(h,r), hh=F(0n),hy=F(0n);
for(let k=0;k<=7;k++){let q=prod(c[k],pw(h,k-7));hh=sum(hh,prod(q,m(k,1)));hy=sum(hy,prod(q,m(k,2)))}
let d=scale(hh,-1n),ell=scale(sub(unit(1),div(hy,d)),BigInt(r));if(bd(ell)[0]<=0n)throw Error('slope');return {xi:scale(sub(h,z),BigInt(r)),ell,d,h0,lowResidual,highResidual,cl:String(correctedLower(lowResidual))}}
let a1=row(1),a2=row(2), d0=F(0n),e0=F(0n),L0=ck(7,0,0);
for(let k=0;k<=6;k++){let c=ck(k,0,0),p=prod(c,pw(z,k-7));L0=sum(L0,p);d0=sum(d0,scale(p,BigInt(7-k)));let c1=sum(ck(k,0,1),scale(c,BigInt(k*(k-1)-42),12n));e0=sum(e0,prod(c1,pw(z,k-6)))}
let A=div(e0,d0),S=sum(prod(a1.ell,sub(a1.xi,a2.xi)),prod(sub(a1.ell,a2.ell),sub(a2.xi,A))), u=rat('-762713460388919050751491162/59743634866692069835340839'), T=sub(S,scale(L0,...u));
let achieved=[...u.map(String),0];const S2=sum(prod(a2.ell,sub(a1.xi,a2.xi)),prod(sub(a1.ell,a2.ell),sub(a1.xi,A))); for(const [mode,St] of [S,S2].entries())for(let i=-250;i<=-130;i++){const C=sub(St,scale(L0,BigInt(i),16n));if(bd(C)[1]<bd(T)[1]){T=C;achieved=[String(i),'16',mode]}};return {branch,achieved,z:[lo,hi],bound:out(T),pass:20n*bd(T)[1]<-23n*D,raw:out(S),D0:out(d0),D1:out(a1.d),D2:out(a2.d),correctedLow:[a1.cl,a2.cl],faces:[out(a1.lowResidual),out(a1.highResidual),out(a2.lowResidual),out(a2.highResidual)]}}
return range.map(x=>{try{return solve(...x)}catch(e){return {z:x,error:String(e)}}})

}
const ranges=[["363151/100000","363874/100000",0],["363151/100000","363874/100000",1],["363874/100000","364597/100000",0],["363874/100000","364597/100000",1],["364597/100000","365320/100000",0],["364597/100000","365320/100000",1],["365320/100000","366043/100000",0],["365320/100000","366043/100000",1],["366043/100000","366766/100000",0],["366043/100000","366766/100000",1],["366766/100000","367489/100000",0],["366766/100000","367489/100000",1],["367489/100000","368212/100000",0],["367489/100000","368212/100000",1],["368212/100000","368935/100000",0],["368212/100000","368935/100000",1],["368935/100000","369658/100000",0],["368935/100000","369658/100000",1],["369658/100000","370381/100000",0],["369658/100000","370381/100000",1],["370381/100000","371104/100000",0],["370381/100000","371104/100000",1],["371104/100000","371827/100000",0],["371104/100000","371827/100000",1],["371827/100000","372550/100000",0],["371827/100000","372550/100000",1],["372550/100000","373273/100000",0],["372550/100000","373273/100000",1],["373273/100000","373996/100000",0],["373273/100000","373996/100000",1],["373996/100000","374719/100000",0],["373996/100000","374719/100000",1],["374719/100000","375400/100000",0],["374719/100000","375400/100000",1],["377700/100000","378334/100000",0],["377700/100000","378334/100000",1],["378334/100000","379057/100000",0],["378334/100000","379057/100000",1],["379057/100000","379780/100000",0],["379057/100000","379780/100000",1],["379780/100000","380503/100000",0],["379780/100000","380503/100000",1],["380503/100000","381226/100000",0],["380503/100000","381226/100000",1],["381226/100000","381949/100000",0],["381226/100000","381949/100000",1],["381949/100000","382672/100000",0],["381949/100000","382672/100000",1],["382672/100000","383395/100000",0],["382672/100000","383395/100000",1],["383395/100000","384118/100000",0],["383395/100000","384118/100000",1],["384118/100000","384841/100000",0],["384118/100000","384841/100000",1],["384841/100000","385564/100000",0],["384841/100000","385564/100000",1],["385564/100000","386287/100000",0],["385564/100000","386287/100000",1]];
// Coverage of both primitive halves, on two exterior intervals, no gaps.
for(const h of [0,1]){
  const units=ranges.filter(x=>x[2]===h).map(x=>x.slice(0,2).map(v=>Number(v.split('/')[0])));
  let end=363151, gaps=0;
  for (const [a,b] of units) {
    if(a!==end){assert.deepEqual([end,a],[375400,377700]);gaps++;}
    assert(b>a);end=b;
  }
  assert.equal(gaps,1);assert.equal(end,386287);
}
const receipts=replay(srcs.map(x=>x.toString('utf8')),ranges);
assert.equal(receipts.length,58);
for (const r of receipts) { assert.equal(r.pass,true,JSON.stringify(r));console.log(JSON.stringify(r)); }

