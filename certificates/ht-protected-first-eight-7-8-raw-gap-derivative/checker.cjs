const fs=require('node:fs'),crypto=require('node:crypto'),assert=require('node:assert/strict');
const p=process.argv.slice(2);assert(p.length===2||p.length===5,'usage: node checker.cjs OLD ALIGNED [A6quarter A7quarter slab|all]');
const files=p.slice(0,2).map(x=>fs.readFileSync(x)),sha=['9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04','02822b98d1db0d10f38b2fb90013332943bc82a1099b000534e529a751d43bef'];
files.forEach((x,i)=>assert.equal(crypto.createHash('sha256').update(x).digest('hex'),sha[i]));
const inp=files.map(x=>x.toString('utf8')),D=1n<<92n,num=x=>BigInt(x.split('/')[0]);
function propose(srcs,N,face,centers,tCtr){
const [old,j]=srcs.map(JSON.parse), Q=s=>{let [a,b="1"]=String(s).split("/");return Number(a)/Number(b)},V={...j.variables,O5:old.boxes.O5},names=Object.keys(V),coef=j.polys.map(a=>a.map(b=>Object.entries(b).map(([q,w])=>[names.indexOf(q),Q(w)]))),bounds=names.map(k=>V[k].map(Q)), x=bounds.map(([a,b],i)=>a+(b-a)*(centers[names[i]]??.5));
function bin(n,k){let a=1;for(let i=0;i<k;i++)a=a*(n-i)/(i+1);return a}
const terms=Array.from({length:8},(_,k)=>Array.from({length:Math.floor(k/2)+1},(_,i)=>[k-2*i,2*i,bin(k,2*i)]));
function F(t){let mu=[1,t/6,t*t/12-t*t*t/60,5*t**3/72-t**4/24+t**5/126],m=coef.map(a=>a.reduce((s,row,i)=>s+row.reduce((r,[j,w])=>r+x[j]*w,0)*t**i,0)),grad=coef.map(a=>{let g=names.map(()=>0);for(let i=0;i<a.length;i++)for(const [j,w] of a[i])g[j]+=w*t**i;return g});return (h,y,given=false)=>{let H=0,Hh=0,Hy=0,G=names.map(()=>0);for(let k=0;k<8;k++)for(let i=0;i<terms[k].length;i++){let[a,b,c]=terms[k][i],q=c*h**a*y**b*mu[i],v=q*m[k];H+=v;if(a)Hh+=v*a/h;if(b)Hy+=v*b/y;if(given)for(let l=0;l<G.length;l++)G[l]+=q*grad[k][l];}return[H,Hh,Hy,G]}}
function height(f,h,y){for(let i=0;i<8;i++){let [a,b]=f(h,y);h-=a/b}let [a,b,c,g]=f(h,y,true);return [h,-c/b,g.map(q=>-q/b)]}
const t=tCtr,f=F(t),z=height(F(0),3.75,3.75)[0];
function cross(u){let g=F(u),y=z,hl=z+12*u,hh=z+11*t;for(let i=0;i<7;i++){let [a,ay]=height(g,hl,y),[b,by]=height(f,hh,y);hl=a;hh=b;y-=((b-y)/t-(a-y)/u)/((by-1)/t-(ay-1)/u);}
 let L=height(g,hl,y),H=height(f,hh,y),A=height(f,hh,y-face),B=height(f,hh,y+face),LA=height(g,hl,y-face),LB=height(g,hl,y+face),Dy=H[2].map((_,j)=>-(H[2][j]/t-L[2][j]/u)/((H[1]-1)/t-(L[1]-1)/u)),chain=r=>r[2].map((x,j)=>x+r[1]*Dy[j]);
 return {y:[y,Dy],hl:[L[0],chain(L)],hh:[H[0],chain(H)],ha:[A[0],chain(A)],hb:[B[0],chain(B)],la:[LA[0],chain(LA)],lb:[LB[0],chain(LB)],ky:[L[1],H[1]]}}
const rpt=(x)=>Math.round(x*1e12)+"/1000000000000", out=[];
for(let j=0;j<N;j++){
 let lo=(7*N+j)/(56*N),hi=(7*N+j+1)/(56*N),a=cross(lo),b=cross(hi),m=cross((lo+hi)/2);
 let q={lo:(7*N+j)+"/"+(56*N),hi:(7*N+j+1)+"/"+(56*N)};
 for(let k of ["y","hl","hh","ha","hb","la","lb"]){q[k]=[rpt(m[k][0]),rpt((b[k][0]-a[k][0])/(hi-lo)),m[k][1].map(rpt)]}
 q.ky=m.ky.map(rpt);out.push(q);
}
return {z:rpt(z),names,out}
}

function build(srcs, i,j,st,nt,nu,opts,gen){
 const [a,b]=[2*i+1,2*j+1],centers={A6:a/(2*(opts.na??4)),A7:b/(2*(opts.nb??4))},cs={A6:a+'/'+(2*(opts.na??4)),A7:b+'/'+(2*(opts.nb??4))};
 for(const [k,v] of Object.entries(opts.ec??{})){cs[k]=v;const [a,b]=v.split('/');centers[k]=Number(a)/Number(b)}
 const num0=16*nt+14*st,num1=num0+14,den=3840*nt,tm=(num0+num1)/(2*den),delta=.000001,yface=opts.face;
 let f=Function("srcs","N","face","centers","tCtr",gen), mk=x=>f(srcs,nu,yface,centers,x), d=mk(tm),lo=mk(tm-delta),hi=mk(tm+delta),Q=x=>{const[a,b]=x.split('/');return+a/+b};
 for(let j=0;j<nu;j++)for(const k of ["y","hl","hh","ha","hb","la","lb"])d.out[j][k].push(Math.round((Q(hi.out[j][k][0])-Q(lo.out[j][k][0]))/(2*delta)*1e9)+"/1000000000");
 const floor=Math.floor((Math.min(...d.out.map(q=>Q(q.hl[0])))-.10)*50)+'/50';
 const sp={centers:cs,widths:{A6:'1/'+(opts.na??4),A7:'1/'+(opts.nb??4),...(opts.ew??{})},width:opts.width??'1/10',
 ylo:'-'+opts.Y,yhi:opts.Y,hlo:'-'+opts.L,hhi:opts.L,highLo:'-'+opts.H,highHi:opts.H,hf:opts.F,
 lf:opts.lf,floor,seams:opts.seams??false,tlo:num0+'/'+den,thi:num1+'/'+den,tmid:(num0+num1)+'/'+(2*den)};
 return {d,sp};
}
function checkGauge(srcs,range,spec){
const [old,j]=srcs.map(JSON.parse), D=1n<<92n, nms=[...Object.keys(j.variables).sort(),...Array.from({length:36},(_,i)=>'e'+i),'z','t','yshift','ymean','vshift','u','hle','hhe'];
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



const mus={0:[[0,1,1]],2:[[1,1,6]],4:[[2,1,12],[3,-1,60]],6:[[3,5,72],[4,-1,24],[5,1,126]]};

const keys=Object.keys(j.variables),off={};for(let k of keys){
 let b=k==='O5'?old.boxes[k]:j.variables[k],l=rat(b[0]),r=rat(b[1]),dq=minus(r,l),cc=rat(spec.centers[k]??'1/2'),w=rat(spec.widths[k]??spec.width),
 q=plus(l,qq(dq,cc)),d=qq(dq,qq(w,[1n,2n]));
 if(minus(plus(cc,qq(w,[1n,2n])),[1n,1n])[0]>0n||minus(cc,qq(w,[1n,2n]))[0]<0n)throw Error('impure box '+k);
 V[k]=unit(minus(q,d).join('/'),plus(q,d).join('/'),k);off[k]=sub(V[k],unit(q.join('/')));
}
for(let i=0;i<36;i++)V['e'+i]=unit('-1/1000000000','1/1000000000','e'+i);
function plin(w,u,mid,dt){let y=sum(unit(w[0]),scale(sub(u,mid),...rat(w[1])));for(let k=0;k<keys.length;k++)y=sum(y,scale(off[keys[k]],...rat(w[2][k])));if(w.length>3)y=sum(y,scale(dt,...rat(w[3])));return y}
 const coeff=j.polys.map((v,k)=>v.map((_,i)=>ck(k,0,i)));
function partials(t,h,y){
 const hp=Array.from({length:15},(_,i)=>pw(h,i-8)),yp=Array.from({length:8},(_,i)=>pw(y,i)),tp=Array.from({length:13},(_,i)=>pw(t,i));
 function part(dt,dh,dy){let ret=F(0n);for(let k=0;k<=7;k++)for(let b=0;b<=k;b+=2){
 const a=k-b;if(a<dh||b<dy)continue;let w=C(k,b);
 for(let i=0;i<dh;i++)w*=BigInt(a-i);for(let i=0;i<dy;i++)w*=BigInt(b-i);
 for(const [d,n,den] of mus[b])for(let i=0;i<coeff[k].length;i++){let p=d+i;if(p<dt)continue;let W=w*BigInt(n);for(let l=0;l<dt;l++)W*=BigInt(p-l);
 ret=sum(ret,scale(prod(prod(hp[a-dh+2],prod(yp[b-dy],tp[p-dt])),coeff[k][i]),W,BigInt(den)));}
 }return ret}
 return part;
}
const Hraw=new Map();
for(let k=0;k<=7;k++)for(let b=0;b<=k;b+=2)for(const [d,n,w] of mus[b])for(let i=0;i<coeff[k].length;i++){
 const p=i+d,a=k-b,key=p+','+a+','+b;
 Hraw.set(key,sum(Hraw.get(key)??F(0n),scale(coeff[k][i],C(k,b)*BigInt(n),BigInt(w))));
}
const Hentries=[...Hraw].map(([k,v])=>[k.split(',').map(Number),v]);
function partialsRaw(t,h,y){
 function centered(x,bits){let de=1n<<BigInt(bits),q=fl(x.c*de+D/2n,D);return {p:q,d:de,dev:sub(x,unit(q+'/'+de))};}
 const T=centered(t,11),Y=centered(y,8),H=centered(h,8);
 function ev(L,X){
  if(L.length===0)return F(0n);let r=F(0n);
  for(let j=L.length-1;j>=0;j--){let b=F(0n);for(let i=j;i<L.length;i++)if(L[i]){
   let k=BigInt(i-j);b=sum(b,scale(L[i],C(i,j)*X.p**k,X.d**k));}
   r=sum(b,prod(X.dev,r));
  }return r;
 }
 const outCache=new Map();
 function part(dt,dh,dy){
  const id=dt+','+dh+','+dy;if(outCache.has(id))return outCache.get(id);
  const Z=[];
  for(const [[p,a,b],x] of Hentries){if(p<dt||a<dh||b<dy)continue;
   let q=1n;for(let j=0;j<dt;j++)q*=BigInt(p-j);for(let j=0;j<dh;j++)q*=BigInt(a-j);for(let j=0;j<dy;j++)q*=BigInt(b-j);
   const f=a-dh,g=b-dy,k=p-dt;
   if(!Z[f])Z[f]=[];if(!Z[f][g])Z[f][g]=[];Z[f][g][k]=scale(x,q);
  }
  const A=[];for(let i=0;i<Z.length;i++)if(Z[i]){const B=[];for(let j=0;j<Z[i].length;j++)if(Z[i][j])B[j]=ev(Z[i][j],T);A[i]=ev(B,Y);}
  let result=ev(A,H);outCache.set(id,result);return result;
 }
 return part;
}
function implicit(t,h,y){let p=partials(t,h,y),den=scale(p(0,1,0),-1n),ht=div(p(1,0,0),den),hy=div(p(0,0,1),den),hhh=p(0,2,0),hhy=p(0,1,1);
 const hty=div([p(1,0,1),prod(hhy,ht),prod(p(1,1,0),hy),prod(hhh,prod(ht,hy))].reduce(sum),den);
 const hyy=div([p(0,0,2),scale(prod(hhy,hy),2n),prod(hhh,prod(hy,hy))].reduce(sum),den);
 return {ht,hy,hty,hyy};
}
function face(t,h,y){return partials(t,h,y)(0,0,0)}
function neg(x,k){if(bd(x)[1]>=0n)throw Error(k+' '+out(x))}
function pos(x,k){if(bd(x)[0]<=0n)throw Error(k+' '+out(x))}
function solve(q){
 const t=unit(spec.tlo,spec.thi,'t'),dt=sub(t,unit(spec.tmid)), u=unit(q.lo,q.hi,'u'), [l,b]=[rat(q.lo),rat(q.hi)],mid=unit(qq(plus(l,b),[1n,2n]).join('/')), du=sub(u,mid);
 const lin=w=>plin(w,u,mid,dt);

 const y0=lin(q.y),yspan=unit(spec.ylo,spec.yhi,'ymean'),yM=sum(y0,yspan);
 const hl0=sum(lin(q.hl),scale(yspan,...rat(q.ky[0]))),hh0=sum(lin(q.hh),scale(yspan,...rat(q.ky[1]))),uface=unit(spec.yhi),yl=sub(y0,uface),yr=sum(y0,uface);
 function tube(t,P,y,r,tag){
  const er=unit('-'+r,r),b=partialsRaw(t,sum(P,er),y),den=scale(b(0,1,0),-1n);
  pos(den,tag+' derivative');
  const F=partialsRaw(t,P,y)(0,0,0),ends=bd(div(F,den)),rho=bd(unit(r))[0];
  if(ends[0]<=-rho||ends[1]>=rho)throw Error(tag+' residual leaves tube '+ends.map(q=>String(q)+'/'+String(D)));
  const W=unit(String(min(0n,ends[0]))+'/'+String(D),String(max(0n,ends[1]))+'/'+String(D));
  const G=scale(partialsRaw(t,sum(P,W),y)(0,1,0),-1n);
  return sum(P,div(F,G));
 }

 function reify(x,key){const i=nms.indexOf(key),g=x.g.slice();if(g[i]!==0n)throw Error("reused residual direction");let m=fl(x.l+x.u,2n);g[i]=max(m-x.l,x.u-m);return F(x.c+m,g);}

 const lM=tube(u,hl0,yM,spec.hhi,'early mean gauge'),hM=tube(t,hh0,yM,spec.highHi,'high mean gauge');

 pos(sub(lM,unit(spec.floor??'26/5')),'early mean-tail membership');
 const hMt=sub(hM,scale(t,8n));pos(sub(hMt,unit('18/5')),'high mean chart lower');pos(sub(unit('41/10'),hMt),'high mean chart upper');
 const mtail=partialsRaw(u,unit(spec.floor??'26/5'),yM);for(let n=1;n<=7;n++)neg(mtail(0,n,0),'mean early upper-tail '+n);
 const lyM=implicit(u,lM,yM).hy,hyM=implicit(t,hM,yM).hy;
 const Dq=sub(prod(u,sub(unit(1),hyM)),prod(t,sub(unit(1),lyM)));
 const la0=tube(u,lin(q.hl),y0,spec.hhi,'early centered gauge'),ha0=tube(t,lin(q.hh),y0,spec.highHi,'high centered gauge');
 const Q0=sub(prod(u,sub(ha0,y0)),prod(t,sub(la0,y0)));
 const Y=reify(div(Q0,Dq),'yshift'),y=sum(y0,Y);
 const hl=reify(tube(u,sum(lin(q.hl),scale(Y,...rat(q.ky[0]))),y,spec.hhi,'early interior'),'hle');
 const hh=reify(tube(t,sum(lin(q.hh),scale(Y,...rat(q.ky[1]))),y,spec.highHi,'high interior'),'hhe');

 const hla=tube(u,lin(q.la),yl,spec.lf,'early cross left'),hlb=tube(u,lin(q.lb),yr,spec.lf,'early cross right');
 const hha=tube(t,lin(q.ha),yl,spec.hf,'high cross left'),hhb=tube(t,lin(q.hb),yr,spec.hf,'high cross right');
 pos(sub(prod(u,sub(hha,yl)),prod(t,sub(hla,yl))),'cross left multiplied raw comparison');
 neg(sub(prod(u,sub(hhb,yr)),prod(t,sub(hlb,yr))),'cross right multiplied raw comparison');
 pos(sub(hl,unit(spec.floor??'26/5')),'low upper-tail membership');
 const hat=sub(hh,scale(t,8n));pos(sub(hat,unit('18/5')),'high chart lower');pos(sub(unit('41/10'),hat),'high chart upper');
 const lowTail=partialsRaw(u,unit(spec.floor??'26/5'),y);for(let n=1;n<=7;n++)neg(lowTail(0,n,0),'low upper-tail derivative '+n);
 const low=implicit(u,hl,y),high=implicit(t,hh,y),L=div(sub(hl,y),u),Lu=div(sub(low.ht,L),u),B=div(sub(unit(1),low.hy),u),Bu=div(scale(sum(low.hty,B),-1n),u),By=div(scale(low.hyy,-1n),u);
 const A=sub(unit(1),high.hy),DD=sub(A,prod(t,B)),R=sub(L,high.ht),Ay=scale(high.hyy,-1n),corr=sub(prod(t,high.hty),high.hy);
 pos(DD,'actual implicit D');pos(R,'actual R');
 const tail=prod(prod(prod(t,Lu),R),sub(prod(A,By),prod(B,Ay))),N=sub(prod(DD,sum(prod(prod(A,R),Bu),prod(prod(B,Lu),sum(unit(1),corr)))),tail);
 const K=sub(sum(sub(sub(low.ht,L),prod(A,R)),sub(prod(sub(low.ht,L),corr),div(prod(prod(A,R),low.hty),B))),div(prod(prod(t,sub(low.ht,L)),prod(R,sub(div(prod(A,By),B),Ay))),DD));
 const N2=prod(div(prod(DD,B),u),K);

 const lowZero=partials(u,hl,y)(0,0,0),highZero=partials(t,hh,y)(0,0,0),crossZero=sub(prod(u,sub(hh,y)),prod(t,sub(hl,y)));
 const il=nms.indexOf('hle'),ih=nms.indexOf('hhe');
 function eraseHeight(X){
  if(lowZero.g[il]===0n||highZero.g[ih]===0n)return X;
  return sub(sub(X,scale(lowZero,X.g[il],lowZero.g[il])),scale(highZero,X.g[ih],highZero.g[ih]));
 }
 const q0=eraseHeight(crossZero);
 function better(X){let Z=eraseHeight(X),best=min(bd(X)[1],bd(Z)[1]);
  for(let i=0;i<nms.length;i++)if(q0.g[i]!==0n){let C=sub(Z,scale(q0,Z.g[i],q0.g[i]));best=min(best,bd(C)[1]);}
  return best;
 }
 const upper=min(better(N),better(N2));
 return {u:[q.lo,q.hi],N:[out(N)[0],String(upper)+'/'+String(D)],D:out(DD),R:out(R),Y:out(Y)};
}
function seam(q,r){const t=unit(spec.tlo,spec.thi,'t'),dt=sub(t,unit(spec.tmid)),u=unit(q.hi), edge=(p,k,which)=>{const [a,b]=[rat(p.lo),rat(p.hi)],mid=unit(qq(plus(a,b),[1n,2n]).join('/')),du=sub(u,mid);return plin(p[k],u,mid,dt);};const yl=edge(q,'y'),yr=edge(r,'y'),hl=edge(q,'hl'),hr=edge(r,'hl');let delta=bd(sub(yl,yr));if(delta[0]<=bd(unit(spec.ylo))[0]||delta[1]>=bd(unit(spec.yhi))[1])throw Error('no y seam');let dh=bd(sub(hl,hr));if(dh[0]<=bd(unit(spec.hlo))[0]||dh[1]>=bd(unit(spec.hhi))[1])throw Error('no h seam');neg(partials(u,sum(hl,unit('-1/1000','1/1000')),sum(yl,unit('-1/500','1/500')))(0,1,0),'seam low derivative');}
if(spec.seams)for(let i=1;i<range.length;i++)seam(range[i-1],range[i]);if(spec.seamOnly)return {seams:range.length-1};return range.map(x=>{try{return solve(x)}catch(e){return {u:[x.lo,x.hi],error:String(e)}}})}
function eq(a,b){const [n,d]=a.split('/').map(BigInt),[m,e]=b.split('/').map(BigInt);assert.equal(n*e,m*d);}
const gen=propose.toString().replace(/^function propose\([^)]*\)\{/,'').replace(/\}$/,'');
const ai=p.length===2?1:Number(p[2]),aj=p.length===2?3:Number(p[3]),minSt=p[4]==='all'?0:p.length===2?7:Number(p[4]),maxSt=p[4]==='all'?7:minSt;
assert([ai,aj].every(x=>Number.isInteger(x)&&0<=x&&x<=3));assert(Number.isInteger(minSt)&&0<=minSt&&minSt<=7);
const expected={"10":[208,28,36,224,172,"-230736970445309900809568700"],"11":[208,28,36,224,172,"-315637784077469968645489204"],"12":[204,29,35,224,169,"-51032841086806756347018592"],"13":[196,31,33,224,163,"-14871437192588744451273588"],"20":[212,27,37,224,175,"-72012442394225936580697081"],"21":[208,28,36,224,172,"-117085571597690450758349371"],"22":[208,28,36,224,172,"-198267185996878153537776154"],"23":[208,28,36,224,172,"-270838191892592647968712934"],"30":[220,25,39,224,181,"-304099533765922102122196789"],"31":[220,25,39,224,181,"-408317990511108124116750751"],"32":[212,27,37,224,175,"-18454488176982232084883980"],"33":[208,28,36,224,172,"-64576698723210455555962664"],"00":[204,29,35,224,169,"-36908904195048869938244563"],"01":[200,30,34,224,166,"-83183830890719127297313581"],"02":[196,31,33,224,163,"-128455515738632921186329064"],"03":[196,31,33,224,163,"-216713439823289823980660934"]};
const maxN=a=>a.map(x=>num(x.N[1])).reduce((x,y)=>x>y?x:y);
const opt={width:"1",face:.0035,Y:"7/2000",L:"1/100",H:"1/150",F:"1/400",lf:"1/120"};
const Z=JSON.parse(inp[1]),AI=Object.keys(Z.variables).indexOf("A5");assert(AI>=0);
const qrat=s=>{const [a,b='1']=s.split('/');return [BigInt(a),BigInt(b)]};
const qplus=(a,b)=>[a[0]*b[1]+b[0]*a[1],a[1]*b[1]];
const qsub=(a,b)=>qplus(a,[-b[0],b[1]]);
const qmul=(a,b)=>[a[0]*b[0],a[1]*b[1]];
const wd=qsub(qrat(Z.variables.A5[1]),qrat(Z.variables.A5[0]));
function recenter(q,j){
 const r={...q},off=qmul(wd,[BigInt(2*j-3),8n]);
 for(const k of ['y','hl']){r[k]=[...q[k]];r[k][0]=qplus(qrat(q[k][0]),qmul(off,qrat(q[k][2][AI]))).join('/');}
 return r;
}
function eq(a,b){const[x,y]=qrat(a),[z,w]=qrat(b);assert.equal(x*w,z*y);}
function cover(q){assert.equal(q.length,8);eq(q[0].lo,'1/8');eq(q.at(-1).hi,'1/7');for(let i=1;i<q.length;i++)eq(q[i-1].hi,q[i].lo);}
function good(x){return x&&!x.error&&num(x.N[1])<0n&&num(x.D[0])>0n&&num(x.D[1])<D&&num(x.R[0])>0n;}
const out=[],start=Date.now();let calls=0,unsplit=0,splits=0,seams=0,prev=null;
function objective(q,sp){assert(++calls<=320&&Date.now()-start<240000,'cap');const a=checkGauge(inp,[q],sp);assert.equal(a.length,1);return a[0];}
for(let st=minSt;st<=maxSt;st++){
 const slab0=calls,e0=out.length,u0=unsplit,s0=splits,m0=seams,mask=[];
 const base=build(inp,ai,aj,st,8,8,opt,gen), qs=Array.from({length:4},(_,j)=>build(inp,ai,aj,st,8,8,{...opt,ec:{A5:(2*j+1)+"/8"},ew:{A5:"1/4"}},gen));
 cover(base.d.out);qs.forEach((a,j)=>{cover(a.d.out);eq(a.sp.centers.A5,(2*j+1)+"/8");eq(a.sp.widths.A5,"1/4");});
 if(st===0)eq(base.sp.tlo,"1/240");else if(prev!==null)eq(base.sp.tlo,prev);
 if(st===7)eq(base.sp.thi,"1/128");eq(base.sp.tlo,(128+14*st)+'/30720');eq(base.sp.thi,(142+14*st)+'/30720');prev=base.sp.thi;
 const keep=[];
 for(let u=0;u<8;u++){
  const a=objective(base.d.out[u],base.sp),coarse=good(a);keep.push(coarse);mask.push(coarse?'0':'1');
  if(coarse){unsplit++;out.push(a);assert(19000n*num(a.N[1])<-56n*D);}
  else{
   splits++;
   for(let j=0;j<4;j++){const b=objective(qs[j].d.out[u],qs[j].sp);assert(good(b),JSON.stringify({st,u,j,b}));out.push(b);assert(19000n*num(b.N[1])<-56n*D);}
  }
 }
 for(let j=0;j<4;j++){
  const r=keep.map((c,u)=>c?recenter(base.d.out[u],j):qs[j].d.out[u]);
  const q=checkGauge(inp,r,{...qs[j].sp,seams:true,seamOnly:true});
  assert.equal(q.seams,7);seams+=q.seams;
 }
 const slab={st,mask:mask.join(''),calls:calls-slab0,unsplit:unsplit-u0,splits:splits-s0,seams:seams-m0,accepted:out.length-e0,Nmax:maxN(out.slice(e0)).toString()};console.log(JSON.stringify(slab));
 if(ai===1&&aj===3&&st===7)assert.deepEqual(slab,{st:7,mask:"11111000",calls:28,unsplit:3,splits:5,seams:28,accepted:23,Nmax:"-14871437192588744451273588"});
}
const result=[calls,unsplit,splits,seams,out.length,maxN(out).toString()];
if(p[4]==='all')assert.deepEqual(result,expected[String(ai)+String(aj)]);
console.log(JSON.stringify({rectangle:[ai,aj],slabs:[minSt,maxSt],result}));
