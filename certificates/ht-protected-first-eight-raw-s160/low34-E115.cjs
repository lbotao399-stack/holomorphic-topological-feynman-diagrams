const fs=require('node:fs'),crypto=require('node:crypto'),assert=require('node:assert/strict');
const p=process.argv.slice(2);assert(p.length===5&&p[2]==='low34','OLD ALIGNED low34 START STOP');
const files=p.slice(0,2).map(x=>fs.readFileSync(x)),sha=['9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04','02822b98d1db0d10f38b2fb90013332943bc82a1099b000534e529a751d43bef'];
files.forEach((x,i)=>assert.equal(crypto.createHash('sha256').update(x).digest('hex'),sha[i]));
function f3(srcs,range){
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
function solve(lo,hi,branch){if(branch!==undefined){let a=rat(j.variables.A7[0]),b=rat(j.variables.A7[1]), w=minus(b,a), e=i=>plus(a,qq(w,[BigInt(i),2n])).join('/');V.A7=unit(e(branch),e(branch+1),'A7')};const a=scale(ck(7,0,0),-1n), invA=inv(a);
let z=unit(lo,hi,'z');
if(bd(z)[0]<=0n||bd(z)[1]>=4n*D||100n*bd(a)[0]<=285n*D||100n*bd(a)[1]>=296n*D)throw Error('contraction chart');const l0=Array.from({length:7},(_,k)=>prod(ck(k,0,0),pw(z,k-7))).reduce(sum,ck(7,0,0));function correctedLower(x){let b=bd(x)[0];for(let i=-8;i<=8;i++){let q=bd(sub(x,scale(l0,BigInt(i),4n)))[0];b=max(b,q)}return b} function data(h,r,y=z){let x=div(y,h),p=Array.from({length:8},(_,i)=>pw(x,i)); const m=(k,i,mode)=>scale(p[mode===2?i-1:i],...qq(moment(r,i),[C(k,i)*BigInt(mode===1?k-i:mode===2?i:1),1n]));const mk=(k,mode=0)=>{let u=F(0n);for(let i=mode===2?2:0;i<=k;i+=2)u=sum(u,m(k,i,mode));return u};return [p,mk]}
function row(r){let c=Array.from({length:8},(_,k)=>ck(k,r,0)),h0=prod(c[6],invA);
function phi(h){let [p,m]=data(h,r), corr=F(0n);for(let i=2;i<=6;i+=2)corr=sum(corr,scale(p[i],...qq(moment(r,i),[i===4?20n:6n,1n])));corr=prod(h,corr);let d=F(0n);
for(let k=0;k<6;k++)d=sum(d,prod(c[k],prod(pw(h,k-6),m(k))));
return sum(h0,div(sub(prod(d,invA),corr),m(6)))}
const floor=unit(r===1?'16':r===2?'99/10':r===3?'7':r===4?'6':r===5?'11/2':r===6?'21/4':r===7?'5':'39/8'), cap=unit(r===1?'87/5':r===2?'21/2':r===3?'87/10':r===4?'149/20':r===5?'67/10':r===6?'309/50':r===7?'29/5':'138/25'); const highResidual=sub(phi(cap),cap), lowResidual=sub(phi(floor),floor); if(correctedLower(lowResidual)<=0n||bd(highResidual)[1]>=0n||bd(sub(h0,cap))[0]<=0n||bd(sub(h0,floor))[1]*BigInt(r)>=(r===8?16n:r===7?14n:r===6?12n:r===5?10n:r===4?8n:r===3?9n:5n)*D)throw Error('physical faces row '+r+' '+JSON.stringify([out(lowResidual),out(highResidual),out(h0)])); if(4n*bd(h0)[1]>=BigInt(r===1?88:r===2?52:r===3?40:r===4?32:r===5?29:r===6?27:r===7?25:24)*D)throw Error('initial ceiling');
let pmin=D,pmax=-D;
if(true){const base=r===1?128:r===2?99:r===3?56:r===4?48:r===5?44:r===6?42:r===7?40:39;for(let j=0;j<(r===1?48:r===2?31:r===3?24:r===4?16:r===5?14:r===6?12:r===7?10:9);j++){
 const grid=r===2?10:8,u=unit((base+j)+'/'+grid,(base+j+1)+'/'+grid);
 const [x,m]=data(u,r), m6=m(6), dm6=prod(x[1],m(6,2)), im6=inv(m6);
 let N=F(0n),DN=F(0n);
 for(let i=2;i<=6;i+=2){let w=scale(x[i],...qq(moment(r,i),[i===4?20n:6n,1n]));N=sum(N,w);DN=sum(DN,scale(w,BigInt(1-i)))}
 const dL=prod(sum(DN,prod(N,prod(dm6,im6))),im6);let dP=scale(dL,-1n);
 for(let k=0;k<6;k++){let p=prod(pw(u,k-7),im6), W=sum(sub(m(k,1),scale(m(k),6n)),prod(m(k),prod(dm6,im6)));dP=sum(dP,prod(prod(c[k],invA),prod(p,W)))}
 let [l,u2]=bd(dP);pmin=min(pmin,l);pmax=max(pmax,u2);
} if(pmin<=0n||(r<=2?3n:2n)*pmax>=D)throw Error('higher-row contraction '+String(pmin)+' '+String(pmax))}
let h=h0;for(let i=0;i<(r>=3?12:8);i++)h=phi(h);
let e=unit(r>=4?'-2/4096':r===3?'-3/4096':'-5/'+(r*6561),'0');h=sum(h,e);
let [p,m]=data(h,r), hh=F(0n),hy=F(0n);
for(let k=0;k<=7;k++){let q=prod(c[k],pw(h,k-7));hh=sum(hh,prod(q,m(k,1)));hy=sum(hy,prod(q,m(k,2)))}
let d=scale(hh,-1n),ell=scale(sub(unit(1),div(hy,d)),BigInt(r));if(bd(ell)[0]<=0n)throw Error('slope');// True continuation from y=z shifts h by at most eta because |h_y|<1.
const hs=sum(h,unit('-23/2000','23/2000')), ys=sum(z,unit('-23/2000','0'));
const [xs,mm]=data(hs,r,ys);
let Hh=F(0n), Hy=F(0n), Hhh=F(0n), Hhy=F(0n), Hyy=F(0n);
for(let k=0;k<=7;k++){
  let c1=prod(c[k],pw(hs,k-7)), c2=div(c1,hs);
  Hh=sum(Hh,prod(c1,mm(k,1))); Hy=sum(Hy,prod(c1,mm(k,2)));
  for(let j=0;j<=k;j+=2){
    const w=prod(c2,scale(unit(1),...qq(moment(r,j),[C(k,j),1n])));
    if(k-j>=2)Hhh=sum(Hhh,scale(prod(w,xs[j]),BigInt((k-j)*(k-j-1))));
    if(j>=2&&k>j)Hhy=sum(Hhy,scale(prod(w,xs[j-1]),BigInt((k-j)*j)));
    if(j>=2)Hyy=sum(Hyy,scale(prod(w,xs[j-2]),BigInt(j*(j-1))));
  }
}
const ds=scale(Hh,-1n), slope=div(Hy,ds), curv=scale(div(sum(sum(Hyy,scale(prod(Hhy,slope),2n)),prod(Hhh,prod(slope,slope))),ds),BigInt(r));
const QC=bd(curv).map(abs).reduce(max);
if(bd(slope).map(abs).reduce(max)>=D)throw Error('continued height slope exceeds strip guard');
return {QC:String(QC),slope:out(slope),ds:out(ds), curv:out(curv),pmin:String(pmin),pmax:String(pmax),xi:scale(sub(h,z),BigInt(r)),ell,d,h0,lowResidual,highResidual,cl:String(correctedLower(lowResidual))}}
let rows=[row(3),row(4)]; return {z:[lo,hi], branch, QC:rows.map(a=>a.QC), slope:rows.map(a=>a.slope), den:rows.map(a=>a.ds)}}
return range.map(x=>{try{return solve(...x)}catch(e){return {z:x,error:String(e)}}})}
const inp=files.map(x=>x.toString('utf8')),B=1n<<92n,num=x=>BigInt(x.split('/')[0]),mode=p[2],ranges=[["363151/100000","363874/100000",0],["363874/100000","364597/100000",0],["364597/100000","365320/100000",0],["365320/100000","366043/100000",0],["366043/100000","366766/100000",0],["366766/100000","367489/100000",0],["367489/100000","368212/100000",0],["368212/100000","368935/100000",0],["368935/100000","369658/100000",0],["369658/100000","370381/100000",0],["370381/100000","371104/100000",0],["371104/100000","371827/100000",0],["371827/100000","372550/100000",0],["372550/100000","373273/100000",0],["373273/100000","373996/100000",0],["373996/100000","374719/100000",0],["374719/100000","375400/100000",0],["377700/100000","378334/100000",0],["378334/100000","379057/100000",0],["379057/100000","379780/100000",0],["379780/100000","380503/100000",0],["380503/100000","381226/100000",0],["381226/100000","381949/100000",0],["381949/100000","382672/100000",0],["382672/100000","383395/100000",0],["383395/100000","384118/100000",0],["384118/100000","384841/100000",0],["384841/100000","385564/100000",0],["385564/100000","386287/100000",0],["3754/1000","376165/100000",0],["376165/100000","376888/100000",0],["376888/100000","3777/1000",0]];
const sc=x=>{const [a,b=1n]=x.split('/').map(BigInt);assert.equal(a*100000n%b,0n);return a*100000n/b;};
const sorted=ranges.map(a=>a.slice(0,2).map(sc)).sort((x,y)=>x[0]<y[0]?-1:1);let end=363151n;for(const [a,b] of sorted){assert.equal(a,end);assert(b>a);end=b;}assert.equal(end,386287n);assert.equal(ranges.length,32);
const early=ranges.flatMap(q=>[[...q.slice(0,2),0],[...q.slice(0,2),1]]);
const a=Number(p[3]),b=Number(p[4]);assert(Number.isInteger(a)&&Number.isInteger(b)&&0<=a&&a<b&&b<=64&&b-a<=16);for(let i=a;i<b;i++){const r=f3(inp,[early[i]])[0];assert(!r.error,JSON.stringify(r));assert.equal(r.QC.length,2);for(let j=0;j<2;j++){assert(50n*BigInt(r.QC[j])<31n*B,JSON.stringify(r));assert(num(r.den[j][0])>B,JSON.stringify(r));}console.log(JSON.stringify({i,r}));}
