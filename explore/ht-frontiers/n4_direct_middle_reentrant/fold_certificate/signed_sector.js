const text=console.log;
const Q=1n<<96n, abs=x=>x<0n?-x:x, fl=(a,b)=>b<0n?fl(-a,-b):a<0n?-((-a+b-1n)/b):a/b, min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
const F=(a,b=1)=>[fl(BigInt(a)*Q,BigInt(b)),-fl(-BigInt(a)*Q,BigInt(b))], add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y));return [fl(min(p),Q),-fl(-max(p),Q)]}, div=(a,b)=>{if(b[0]<=0n&&b[1]>=0n)throw "div";let p=a.flatMap(x=>b.map(y=>fl(x*Q,y))),q=a.flatMap(x=>b.map(y=>-fl(-x*Q,y)));return [min(p),max(q)]}, isq=n=>{if(n<0n)throw "sqrt";if(n===0n)return n;let x=1n<<BigInt((n.toString(2).length+1)>>1);while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}, sq=a=>[isq(a[0]*Q),1n+isq(a[1]*Q)], pw=(a,n)=>{let r=F(1);while(n--)r=mul(r,a);return r}, show=a=>a.map(x=>Number(x)/Number(Q));


const I=(a,b)=>[a[0],b[1]], pt=(a)=>[a,a], one=F(1), two=F(2), half=F(1,2), powh=(x,k)=>k<0?div(one,sq(x)):mul(pw(x,k),sq(x)); // k=-1,0,1,2,3
const CF=Array.from({length:3},(_,s)=>{let a=[F(1)];for(let j=0;j<384;j++)a.push(mul(a[j],F((3-2*(s+1)+2*j)*(1+2*j),4*(j+1)*(j+2))));return a;});
const clamp=z=>[z[0]<0n?0n:z[0],z[1]>Q?Q:z[1]];

const Cct=[0,240764,960736,2152983,3806023,5903937,8426519,11349477,14644661,18280336,22221488,26430163,30865828,35485766,40245484,45099143,50000000,54900857,59754516,64514234,69134172,73569837,77778512,81719664,85355339,88650523,91573481,94096063,96193977,97847017,99039264,99759236,100000000]; // rational Chebyshev-like nodes
const Gcd=(a,b)=>b?Gcd(b,a%b):a<0n?-a:a;
const Rat=(n,d=1n)=>{let g=Gcd(n,d)*(d<0n?-1n:1n);return [n/g,d/g];};
const Ra=(a,b)=>Rat(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),Rm=(a,b)=>Rat(a[0]*b[0],a[1]*b[1]);
const CW=Cct.map((ci,i)=>{let p=[Rat(1n)];for(let j=0;j<Cct.length;j++)if(i!==j){let a=Rat(-BigInt(Cct[j]),BigInt(ci-Cct[j])),b=Rat(100000000n,BigInt(ci-Cct[j])),v=[...p.map(x=>Rm(a,x)),Rat(0n)];for(let k=0;k<p.length;k++)v[k+1]=Ra(v[k+1],Rm(b,p[k]));p=v;}return p.reduce((a,b,j)=>Ra(a,Rm(b,Rat(1n,BigInt(j+1)))),Rat(0n));});
if(CW.some(x=>x[0]<0n)||CW.reduce(Ra,Rat(0n))[0]!==CW.reduce(Ra,Rat(0n))[1])throw "quadrature weights";
function atSeries(t,sg){let t2=pw(t,2),z=F(0),x=t;for(let j=0;j<48;j++){z=add(z,mul(F(sg===1?1:(j%2?-1:1),2*j+1),x));x=mul(x,t2);}let e=F(1,10n**34n)[1];return add(z,[-e,e]);}
const PI=sub(mul(F(16),atSeries(F(1,5),-1)),mul(F(4),atSeries(F(1,239),-1))), LOG2=mul(F(2),atSeries(F(1,3),1));
function logNeg(w){let k=0,v=w;while(v[1]<Q||v[0]<Q/2n){if(v[0]>=Q/2n)break;v=mul(two,v);k++;}return sub(mul(F(k),LOG2),mul(F(2),atSeries(div(sub(v,one),add(v,one)),1)));}

const KGL=24,fac=n=>{let p=1n;for(let i=2n;i<=BigInt(n);i++)p*=i;return p;};
const bin=(n,k)=>fac(n)/(fac(k)*fac(n-k));
const lpnum=(n,z)=>{let a=0n;for(let k=0;k<=n/2;k++){
 let v=bin(n,k)*bin(2*n-2*k,n)*z**BigInt(n-2*k)*Q**BigInt(2*k);a+=k%2?-v:v;}return a;};
const lpn=(n,z)=>{let p=one,q=z;for(let j=2;j<=n;j++){let r=div(sub(mul(F(2*j-1),mul(z,q)),mul(F(j-1),p)),F(j));p=q;q=r;}return n?q:p;};
const glroot=[],glwt=[];
for(let j=0;j<KGL;j++){
 let u=Math.cos(Math.PI*(j+.75)/(KGL+.5));
 for(let k=0;k<20;k++){let p=1,q=u;for(let n=2;n<=KGL;n++){let r=((2*n-1)*u*q-(n-1)*p)/n;p=q;q=r;}let d=KGL*(p-u*q)/(1-u*u),v=u-q/d;if(v===u)break;u=v;}
 let mid=BigInt(Math.round(u*2**48))*2n**48n,rad=1n<<70n,lo=mid-rad,hi=mid+rad,sl=lpnum(KGL,lo),sh=lpnum(KGL,hi);
 if(lo<=-Q||hi>=Q||sl===0n||sh===0n||(sl>0n)===(sh>0n))throw "root bracket";
 while(hi-lo>1n<<20n){let v=(lo+hi)/2n,sv=lpnum(KGL,v);if(sv===0n){lo=v;hi=v;break;}
  if((sv>0n)===(sl>0n)){lo=v;sl=sv;}else{hi=v;sh=sv;}}
 if(j&&hi>=glroot[j-1][0])throw "overlap root";glroot.push([lo,hi]);
 let p=lpn(KGL-1,[lo,hi]),v=sub(one,mul([lo,hi],[lo,hi])),w=div(v,mul(F(KGL*KGL),mul(p,p)));if(w[0]<=0n)throw "nonpositive GL weight";glwt.push(w);
}
const st=glroot.map(z=>mul(half,add(one,z))),wt=glwt;
let sw=wt.reduce(add,F(0));if(sw[0]>Q||sw[1]<Q)throw "weight sum";

const absmax=a=>max(a.map(abs)),up=(a,b)=>-fl(-a*b,Q), B=(a,r=0n)=>[a,r], bJ=x=>B(x),
 ba=(a,b)=>B(add(a[0],b[0]),a[1]+b[1]), bn=a=>B(neg(a[0]),a[1]), bs=(a,b)=>ba(a,bn(b)),
 bm=(a,b)=>B(mul(a[0],b[0]),up(absmax(a[0]),b[1])+up(absmax(b[0]),a[1])+up(a[1],b[1])),
 bp=(a,n)=>{let z=B(one);while(n--)z=bm(z,a);return z;}, bl=a=>a[0][0]-a[1], bu=a=>absmax(a[0])+a[1];
const ll=F(1,32), lp=mul(F(-5),LOG2), H0=72, KP=24, BIG=2;

const sinc=(x,cs)=>{let z=cs?one:x,s=z,xx=mul(x,x);for(let j=1;j<36;j++){z=mul(neg(xx),mul(z,F(1,(2*j+(cs?0:1))*(2*j-(cs?1:0)))));s=add(s,z);}let e=F(1,10n**32n)[1];return add(s,[-e,e]);};
const pointgeom=(c,q)=>{let d=sq(sub(one,pw(c,2))),theta=sub(mul(half,PI),atSeries(div(c,d),-1)),phi=mul(q,theta),p=sinc(phi,true),s=sinc(phi,false);
 let R=div(c,add(c,p)),S=sub(one,R),z=div(mul(R,s),d),ts=[mul(half,sub(S,z)),mul(half,add(S,z)),R],pins=[[c,d],[c,neg(d)],[neg(p),s]];return {ts,pins};};
const pg=(g,i,j)=>B(g.pins[i][j],g.rp?.[i]??0n),tg=(g,i)=>B(g.ts[i],g.rt??0n);
const geomD=(u,g,j,k,ball=false)=>{if(ball){let X=ba(pg(g,k,0),bm(u,bs(pg(g,j,0),pg(g,k,0)))),Y=ba(pg(g,k,1),bm(u,bs(pg(g,j,1),pg(g,k,1))));let D1=ba(bp(X,2),bp(Y,2)),SX=ba(pg(g,k,0),pg(g,j,0)),SY=ba(pg(g,k,1),pg(g,j,1)),D2=ba(bp(bs(bm(B(two),u),B(one)),2),bm(bm(u,bs(B(one),u)),ba(bp(SX,2),bp(SY,2))));return bl(D1)>=bl(D2)?D1:D2;}
 let X=add(g.pins[k][0],mul(u,sub(g.pins[j][0],g.pins[k][0]))),Y=add(g.pins[k][1],mul(u,sub(g.pins[j][1],g.pins[k][1])));return add(pw(X,2),pw(Y,2));};
const Wt=(a)=>div(sq(mul(a[0],a[1])),sq(a[2]));
function orig(l,u,g,i,j,k,ball=false){
 const A=ball?ba:add,M=ball?bm:mul,S=ball?bs:sub,C=ball?B:x=>x,one0=C(one);
 let r=S(one0,l),t=g.ts.map((x,i)=>M(r,ball?tg(g,i):C(x)));
 t[j]=A(t[j],M(l,u));t[k]=A(t[k],M(l,S(one0,u)));return t;
}
function corner(x,z,g,i,j,k,swap,second,ball=false){
 const A=ball?ba:add,M=ball?bm:mul,S=ball?bs:sub,C=ball?B:x=>x,P=ball?bp:pw,O=C(one);
 let a=second?P(z,2):z, r=second?M(x,a):x,v=second?x:M(x,a),l=S(O,r),u=swap?S(O,v):v;
 let near=swap?k:j,far=swap?j:k;
 let t=[];t[i]=(ball?tg(g,i):C(g.ts[i]));t[near]=second?A(M(a,(ball?tg(g,near):C(g.ts[near]))),l):A((ball?tg(g,near):C(g.ts[near])),M(l,a));
 t[far]=A(M(r,(ball?tg(g,far):C(g.ts[far]))),M(l,S(O,v)));
 let ji=P(x,(i===2||near===2)?1:2);
 if(second)ji=M(C(two),M(ji,P(z,i===2?0:2)));
 return {l,u,t,ji};
}
function outerVal(l,u,t,ji,g,i,j,k){
 let D=geomD(u,g,j,k),L=mul(pw(l,2),D);
 return mul(g.ts[i],mul(ji,mul(Wt(t),div(sub(div(F(9),L),one),mul(L,sq(D))))));
}
function outerBound(l,u,t,ji,g,i,j,k){
 let ld=bl(l),D=geomD(u,g,j,k,true),dd=bl(D);
 if(ld<=0n||dd<=0n||bl(t[0])<=0n||bl(t[1])<=0n||bl(t[2])<=0n)return null;
 let L=mul(pw(pt(ld),2),pt(dd)),w=div(sq(mul(pt(bu(t[0])),pt(bu(t[1])))),sq(pt(bl(t[2]))));
 return mul(g.ts[i],mul(pt(bu(ji)),mul(w,div(add(div(F(9),L),one),mul(L,sq(pt(dd)))))))[1];
}
const polyMul=(a,b)=>{let c=Array.from({length:a.length+b.length-1},()=>F(0));for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=add(c[i+j],mul(a[i],b[j]));return c;};
function innerVal(u,g,i,j,k){
 let ee=[F(0),F(0),F(0)];ee[j]=u;ee[k]=sub(one,u);
 let rr=ee.map((x,z)=>mul(ll,sub(div(x,g.ts[z]),one)));
 let P=[F(0),F(0),F(0)],D=[one];for(let n=0;n<3;n++){
  let qq=[one];for(let m=0;m<3;m++)if(m!==n)qq=polyMul(qq,[one,rr[m]]);
  for(let k=0;k<=2;k++)P[k]=add(P[k],mul(F(n===2?-1:1,2),mul(rr[n],qq[k])));
  D=polyMul(D,[one,rr[n]]);
 }
 let a=[Wt(g.ts)];
 for(let n=0;n<H0;n++){
   let x=F(0);for(let m=0;m<=2;m++)if(n>=m)x=add(x,mul(P[m],a[n-m]));
   for(let m=1;m<=3;m++)if(n+1-m>=1)x=sub(x,mul(mul(F(n+1-m),D[m]),a[n+1-m]));
   a.push(div(x,F(n+1)));
 }
 let DD=geomD(u,g,j,k),rt=sq(DD),log=add(lp,mul(half,neg(logNeg(DD)))),T=[F(0),F(0)];
 for(let si=0;si<2;si++){let L=3+2*si,b=L-2,s=F(0);for(let n=0;n<=H0;n++)s=add(s,mul(a[n],n===b?log:F(1,n-b)));
  T[si]=div(s,mul(pw(ll,b),mul(pw(DD,si+1),rt)));}
 return mul(g.ts[i],sub(mul(F(9),T[1]),T[0]));
}
function innerBound(u,g,i,j,k){
 let DD=geomD(u,g,j,k,true),dd=bl(DD);if(dd<=0n)return null;
 let ee=[B(F(0)),B(F(0)),B(F(0))];ee[j]=u;ee[k]=bs(B(one),u);
 let a=ee.map((x,z)=>bm(bs(x,B(g.ts[z])),B(F(1,16)))), lows=a.map((x,z)=>g.ts[z][0]-bu(x));
 if(lows.some(x=>x<=0n))return null;
 let W=div(sq(mul(pt(g.ts[0][1]+bu(a[0])),pt(g.ts[1][1]+bu(a[1])))),sq(pt(lows[2])));
 let de=pt(dd),rt=sq(de), lg=F(40), bound=F(0),tail=F(0);
 for(let l=0;l<2;l++){let p=2*l+1,scale=div(mul(g.ts[i],F(l?9:1)),mul(pw(ll,p),mul(pw(de,l+1),rt)));
  bound=add(bound,mul(scale,mul(W,add(two,mul(lg,F(1,2**p))))));
  tail=add(tail,mul(scale,mul(W,F(1,2n**BigInt(H0)))));}
 return [bound[1],tail[1]];
}
const mid=(a,b)=>fl(a+b,2n), rr=(a,b)=>(3n*(b-a)+1n)/2n;
const panelBall=(a,b)=>B(pt(mid(a,b)),rr(a,b));
function integrate1(bnd,val){
 let stack=[[0n,Q]],out=F(0),np=0;
 while(stack.length){
 let [a,b]=stack.pop(),p=bnd(panelBall(a,b)),m=mid(a,b);
 if(!p){if(m===a||m===b)throw "small 1d";stack.push([a,m],[m,b]);continue;}
 let width=pt(b-a),A=F(0);for(let i=0;i<KP;i++)A=add(A,mul(wt[i],val(add(pt(a),mul(width,st[i])))));
 let E=mul(F(4n,3n**48n),[0n,p[0]])[1]+p[1];out=add(out,mul(width,add(A,[-E,E])));np++;
 }
 return [out,np];
}
function integrate2(bnd,val,x0=0n,x1=Q,y0=0n,y1=Q){
 let stack=[[x0,x1,y0,y1]],out=F(0),np=0;
 while(stack.length){
 let [a,b,c,d]=stack.pop(),p=bnd(panelBall(a,b),panelBall(c,d));
 if(p===null){let x=mid(a,b),y=mid(c,d);
  if(b-a>=d-c)stack.push([a,x,c,d],[x,b,c,d]);else stack.push([a,b,c,y],[a,b,y,d]);continue;}
 let X=pt(b-a),Y=pt(d-c),A=F(0),xs=st.map(t=>add(pt(a),mul(X,t))),ys=st.map(t=>add(pt(c),mul(Y,t)));
 for(let i=0;i<KP;i++){let t=F(0);for(let j=0;j<KP;j++)t=add(t,mul(wt[j],val(xs[i],ys[j])));A=add(A,mul(wt[i],t));}
 let E=mul(F(8n,3n**48n),[0n,p])[1];out=add(out,mul(mul(X,Y),add(A,[-E,E])));np++;
 }
 return [out,np];
}
function pointF(c,q){
 let g=pointgeom(c,q),out=F(0),stats=[];
 for(let i=0;i<3;i++){let j=(i+1)%3,k=(i+2)%3;
 let [a,n]=integrate1(u=>innerBound(u,g,i,j,k),u=>innerVal(u,g,i,j,k));out=add(out,a);stats.push(n);
 let [b,m]=integrate2((l,u)=>outerBound(l,u,orig(l,u,g,i,j,k,true),B(one),g,i,j,k),(l,u)=>outerVal(l,u,orig(l,u,g,i,j,k),one,g,i,j,k),ll[0],Q/2n);
 out=add(out,b);stats.push(m);
 for(let swap of [false,true])for(let sec of [false,true]){
 let [r,p]=integrate2((x,z)=>{let A=corner(x,z,g,i,j,k,swap,sec,true);return outerBound(A.l,A.u,A.t,A.ji,g,i,j,k);},(x,z)=>{let A=corner(x,z,g,i,j,k,swap,sec);return outerVal(A.l,A.u,A.t,A.ji,g,i,j,k);},0n,Q/2n);
 out=add(out,r);stats.push(p);}
 }
 return [out,stats];
}

const zpad=2**-1070, eps=2**-52, dm=x=>x-(Math.abs(x)*eps+zpad),du=x=>x+(Math.abs(x)*eps+zpad);
const FD=(a,b=1)=>{let x=a/b;return [dm(x),du(x)];}, oo=[1,1], dd2=[2,2], hh=[.5,.5];
const da=(a,b)=>[dm(a[0]+b[0]),du(a[1]+b[1])],dn=a=>[-a[1],-a[0]],ds=(a,b)=>da(a,dn(b));
function dmu(a,b){let x=a[0]*b[0],y=a[0]*b[1],z=a[1]*b[0],w=a[1]*b[1];return [dm(Math.min(x,y,z,w)),du(Math.max(x,y,z,w))];}
function ddi(a,b){if(b[0]<=0&&b[1]>=0)throw "double division";let x=a[0]/b[0],y=a[0]/b[1],z=a[1]/b[0],w=a[1]/b[1];return [dm(Math.min(x,y,z,w)),du(Math.max(x,y,z,w))];}
function dqp(a,n){let z=oo;while(n--)z=dmu(z,a);return z;}
function dqr(a){if(a[0]<0)throw "sqrt";let lo=dm(Math.sqrt(a[0])),hi=du(Math.sqrt(a[1]));while(du(lo*lo)>a[0])lo=dm(lo);while(dm(hi*hi)<a[1])hi=du(hi);return [lo,hi];}
const dbi=a=>[dm(Number(a[0])/2**96),du(Number(a[1])/2**96)];
const DL2=dbi(LOG2), DLP=dmu([-5,-5],DL2), Dll=[1/32,1/32], dwt=wt.map(dbi), dst=st.map(dbi);
function dlog(a){let v=a,k=0;while(v[0]<.5){v=dmu(dd2,v);k++;}while(v[0]>1){v=dmu(hh,v);k--;}
 let r=ddi(ds(v,oo),da(v,oo)),p=r,t=r,r2=dmu(r,r);if(Math.max(Math.abs(r[0]),Math.abs(r[1]))>.34)throw "invalid log chart";
 for(let j=1;j<48;j++){p=dmu(p,r2);t=da(t,ddi(p,[2*j+1,2*j+1]));}
 return da(ds(dmu(dd2,t),dmu([k,k],DL2)),[-1e-30,1e-30]);}
const dsum=(a,v)=>{let j=0;while(a[j]){v=da(a[j],v);a[j]=null;j++;}a[j]=v;};
const dfinish=a=>a.filter(v=>v).reduce(da,[0,0]);
function dgeomD(u,g,j,k){
 let X=da(g.pins[k][0],dmu(u,ds(g.pins[j][0],g.pins[k][0]))),Y=da(g.pins[k][1],dmu(u,ds(g.pins[j][1],g.pins[k][1])));let D=da(dqp(X,2),dqp(Y,2));if(D[0]<=0)throw "angular";return D;
}
const dwt0=(a)=>dqr(ddi(dmu(a[0],a[1]),a[2]));
function dorig(l,u,g,i,j,k){
 let r=ds(oo,l),t=g.ts.map(x=>dmu(r,x));t[j]=da(t[j],dmu(l,u));t[k]=da(t[k],dmu(l,ds(oo,u)));return t;
}
function dcorner(x,z,g,i,j,k,swap,second){
 let a=second?dqp(z,2):z, r=second?dmu(x,a):x,v=second?x:dmu(x,a),l=ds(oo,r),u=swap?ds(oo,v):v;
 let near=swap?k:j,far=swap?j:k;let t=[];
 t[i]=g.ts[i];t[near]=second?da(dmu(a,g.ts[near]),l):da(g.ts[near],dmu(l,a));t[far]=da(dmu(r,g.ts[far]),dmu(l,ds(oo,v)));
 let ji=dqp(x,(i===2||near===2)?1:2);if(second)ji=dmu(dd2,dmu(ji,dqp(z,i===2?0:2)));return {l,u,t,ji};
}
function douter(l,u,t,ji,g,i,j,k){
 let D=dgeomD(u,g,j,k),L=dmu(dqp(l,2),D);
 return dmu(g.ts[i],dmu(ji,dmu(dwt0(t),ddi(ds(ddi([9,9],L),oo),dmu(L,dqr(D))))));
}
const dpoly=(a,b)=>{let c=Array.from({length:a.length+b.length-1},()=>[0,0]);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=da(c[i+j],dmu(a[i],b[j]));return c;};
function dinner(u,g,i,j,k){
 let ee=[[0,0],[0,0],[0,0]];ee[j]=u;ee[k]=ds(oo,u);
 let rr=ee.map((x,z)=>dmu(Dll,ds(ddi(x,g.ts[z]),oo)));
 let P=[[0,0],[0,0],[0,0]],D=[oo];for(let n=0;n<3;n++){
  let qq=[oo];for(let m=0;m<3;m++)if(m!==n)qq=dpoly(qq,[oo,rr[m]]);
  for(let k=0;k<=2;k++)P[k]=da(P[k],dmu(n===2?[-.5,-.5]:hh,dmu(rr[n],qq[k])));
  D=dpoly(D,[oo,rr[n]]);
 }
 let a=[dwt0(g.ts)];
 for(let n=0;n<H0;n++){
   let x=[0,0];for(let m=0;m<=2;m++)if(n>=m)x=da(x,dmu(P[m],a[n-m]));
   for(let m=1;m<=3;m++)if(n+1-m>=1)x=ds(x,dmu(dmu([n+1-m,n+1-m],D[m]),a[n+1-m]));
   a.push(ddi(x,[n+1,n+1]));
 }
 let DD=dgeomD(u,g,j,k),rt=dqr(DD),log=da(DLP,dmu(hh,dlog(DD))),T=[];
 for(let si=0;si<2;si++){let L=3+2*si,b=L-2,s=[0,0];for(let n=0;n<=H0;n++)s=da(s,dmu(a[n],n===b?log:FD(1,n-b)));
 T.push(ddi(s,dmu(dqp(Dll,b),dmu(dqp(DD,si+1),rt))));}
 return dmu(g.ts[i],ds(dmu([9,9],T[1]),T[0]));
}
function dint1(bnd,val){
 let stack=[[0n,Q]],out=[],np=0;
 while(stack.length){
 let [a,b]=stack.pop(),p=bnd(panelBall(a,b)),m=mid(a,b);
 if(!p){if(m===a||m===b)throw "small 1d";stack.push([a,m],[m,b]);continue;}
 let width=dbi(pt(b-a)),aa=dbi(pt(a)),A=[];for(let i=0;i<KP;i++)dsum(A,dmu(dwt[i],val(da(aa,dmu(width,dst[i])))));
 let E=dbi([0n,mul(F(4n,3n**48n),[0n,p[0]])[1]+p[1]])[1];dsum(out,dmu(width,da(dfinish(A),[-E,E])));np++;
 }
 return [dfinish(out),np];
}
function dint2(bnd,val,x0=0n,x1=Q,y0=0n,y1=Q){
 let stack=[[x0,x1,y0,y1]],out=[],np=0;
 while(stack.length){
 let [a,b,c,d]=stack.pop(),p=bnd(panelBall(a,b),panelBall(c,d));
 if(p===null){let x=mid(a,b),y=mid(c,d);
  if(b-a>=d-c)stack.push([a,x,c,d],[x,b,c,d]);else stack.push([a,b,c,y],[a,b,y,d]);continue;}
 let X=dbi(pt(b-a)),Y=dbi(pt(d-c)),aa=dbi(pt(a)),cc=dbi(pt(c)),A=[],xs=dst.map(t=>da(aa,dmu(X,t))),ys=dst.map(t=>da(cc,dmu(Y,t)));
 for(let i=0;i<KP;i++){let t=[];for(let j=0;j<KP;j++)dsum(t,dmu(dwt[j],val(xs[i],ys[j])));dsum(A,dmu(dwt[i],dfinish(t)));}
 let E=dbi([0n,mul(F(8n,3n**48n),[0n,p])[1]])[1];dsum(out,dmu(dmu(X,Y),da(dfinish(A),[-E,E])));np++;
 }
 return [dfinish(out),np];
}
function dpointF(c,q){
 let g=pointgeom(c,q),dg={ts:g.ts.map(dbi),pins:g.pins.map(a=>a.map(dbi))},out=[],stats=[];
 for(let i=0;i<3;i++){let j=(i+1)%3,k=(i+2)%3;
 let [a,n]=dint1(u=>innerBound(u,g,i,j,k),u=>dinner(u,dg,i,j,k));dsum(out,a);stats.push(n);
 let [b,m]=dint2((l,u)=>outerBound(l,u,orig(l,u,g,i,j,k,true),B(one),g,i,j,k),(l,u)=>douter(l,u,dorig(l,u,dg,i,j,k),oo,dg,i,j,k),ll[0],Q/2n);
 dsum(out,b);stats.push(m);
 for(let swap of [false,true])for(let sec of [false,true]){
 let [r,p]=dint2((x,z)=>{let A=corner(x,z,g,i,j,k,swap,sec,true);return outerBound(A.l,A.u,A.t,A.ji,g,i,j,k);},(x,z)=>{let A=dcorner(x,z,dg,i,j,k,swap,sec);return douter(A.l,A.u,A.t,A.ji,dg,i,j,k);},0n,Q/2n);
 dsum(out,r);stats.push(p);}
 text({sector:i,a,b,after:dfinish(out)});
 }
 return [dfinish(out),stats];
}

const lR=F(1,8), dlR=[1/8,1/8], dminusOne=[-1,-1];
const bpoly=(a,b)=>{let c=Array.from({length:a.length+b.length-1},()=>B(F(0)));for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=ba(c[i+j],bm(a[i],b[j]));return c;};
const dpolyeval=(p,x)=>p.reduceRight((s,a)=>da(a,dmu(s,x)),[0,0]);
const bpolyeval=(p,x)=>p.reduceRight((s,a)=>ba(a,bm(s,x)),B(F(0)));
function dcoef(u,g,i,j,k){
 let ee=[[0,0],[0,0],[0,0]];ee[j]=u;ee[k]=ds(oo,u);
 let dx=ee.map((x,z)=>ds(x,g.ts[z])), rr=dx.map((x,z)=>ddi(x,g.ts[z]));
 let a=[dwt0(g.ts)],h=[];
 for(let n=0;n<3;n++){
  let a=[0,0];for(let j=0;j<3;j++)a=da(a,dmu(j===2?[-.5,-.5]:hh,dmu(rr[j],dqp(dn(rr[j]),n))));
  h.push(a);}
 for(let n=1;n<=3;n++){let b=[0,0];for(let j=0;j<n;j++)b=da(b,dmu(h[j],a[n-1-j]));a.push(ddi(b,[n,n]));}
 return {a,dx};
}
const bI=a=>[div(one,a[0]),div(pt(a[1]),mul(pt(a[0][0]),pt(bl(a))))[1]];
const bS=a=>[sq(a[0]),div(pt(a[1]),sq(pt(a[0][0])))[1]];
const bW0=g=>bm(bm(bS(tg(g,0)),bS(tg(g,1))),bI(bS(tg(g,2))));
function bcoef(u,g,i,j,k){
 let ee=[B(F(0)),B(F(0)),B(F(0))];ee[j]=u;ee[k]=bs(B(one),u);
 let dx=ee.map((x,z)=>bs(x,tg(g,z))), rr=dx.map((x,z)=>bm(x,bI(tg(g,z))));
 let a=[bW0(g)],h=[];
 for(let n=0;n<3;n++){
  let a=B(F(0));for(let j=0;j<3;j++)a=ba(a,bm(B(F(j===2?-1:1,2)),bm(rr[j],bp(bn(rr[j]),n))));
  h.push(a);}
 for(let n=1;n<=3;n++){let c=B(F(0));for(let j=0;j<n;j++)c=ba(c,bm(h[j],a[n-1-j]));a.push(bm(c,B(F(1,n))));}
 return {a,dx};
}
function dnumpoly(a,dx,g,si){
 let m=1+2*si, T=a.slice(0,m+1),p=dpoly(dpoly(T,T),[g.ts[2],dx[2]]).slice(m+1).map(dn);
 if(!si)p[0]=da(p[0],dmu(dx[0],dx[1]));return [T,p];}
function bnumpoly(a,dx,g,si){
 let m=1+2*si, T=a.slice(0,m+1),p=bpoly(bpoly(T,T),[B(g.ts[2]),dx[2]]).slice(m+1).map(bn);
 if(!si)p[0]=ba(p[0],bm(dx[0],dx[1]));return [T,p];}
function dRpoly(u,g,i,j,k){
 let {a}=dcoef(u,g,i,j,k),D=dgeomD(u,g,j,k),rt=dqr(D),lg=dmu(hh,dlog(D));
 let r3=da(dn(a[0]),dmu(lg,a[1]));
 let r5=da(da(dmu(FD(-1,3),a[0]),dmu([-.5,-.5],a[1])),da(dn(a[2]),dmu(lg,a[3])));
 return dmu(g.ts[i],ddi(ds(ddi(dmu([9,9],r5),D),r3),dmu(D,rt)));
}
function bRpoly(u,g,i,j,k){
 let {a}=bcoef(u,g,i,j,k),D=geomD(u,g,j,k,true),d=bl(D);
 if(d<=0n||4n*d<D[0][0])return null;
 let r3=bu(a[0])+up(F(40)[1],bu(a[1])),r5=up(F(1,3)[1],bu(a[0]))+up(half[1],bu(a[1]))+bu(a[2])+up(F(40)[1],bu(a[3]));
 return [mul(pt(bu(tg(g,i))),div(add(div(mul(F(9),pt(r5)),pt(d)),pt(r3)),mul(pt(d),sq(pt(d)))))[1],0n];
}
function dRnear(l,u,g,i,j,k){
 let {a,dx}=dcoef(u,g,i,j,k),t=dorig(l,u,g,i,j,k),D=dgeomD(u,g,j,k),W=dwt0(t),zz=[];
 for(let si=0;si<2;si++){let [T,p]=dnumpoly(a,dx,g,si);zz.push(ddi(dpolyeval(p,l),dmu(t[2],da(W,dpolyeval(T,l)))));}
 return dmu(g.ts[i],ddi(ds(ddi(dmu([9,9],zz[1]),D),zz[0]),dmu(D,dqr(D))));
}
function bRnear(l,u,g,i,j,k){
 let {a,dx}=bcoef(u,g,i,j,k),t=orig(l,u,g,i,j,k,true),D=geomD(u,g,j,k,true),d=bl(D);
 if(d<=0n||4n*d<D[0][0]||t.some(x=>bl(x)<=0n||4n*bl(x)<3n*x[0][0]))return null;
 let low=mul(half,sq(div(mul(pt(bl(t[0])),pt(bl(t[1]))),pt(bu(t[2])))))[0], zz=[];
 for(let si=0;si<2;si++){let [T,p]=bnumpoly(a,dx,g,si),lb=low+bl(bpolyeval(T,l));if(lb<=0n)return null;
 zz.push(div(pt(bu(bpolyeval(p,l))),mul(pt(bl(t[2])),pt(lb))));}
 return mul(pt(bu(tg(g,i))),div(add(div(mul(F(9),zz[1]),pt(d)),zz[0]),mul(pt(d),sq(pt(d)))))[1];
}
function dRfar(l,u,t,ji,j0,g,i,j,k){
 let {a}=dcoef(u,g,i,j,k),D=dgeomD(u,g,j,k),L=dmu(dqp(l,2),D),W=dmu(ji,dwt0(t)), 
 t1=dmu(j0,dpolyeval(a.slice(0,2),l)),t3=dmu(j0,dpolyeval(a,l));
 return dmu(g.ts[i],ddi(ds(ddi(dmu([9,9],ds(W,t3)),L),ds(W,t1)),dmu(L,dqr(D))));
}
function bRfar(l,u,t,ji,j0,g,i,j,k){
 let {a}=bcoef(u,g,i,j,k),ld=bl(l), D=geomD(u,g,j,k,true),d=bl(D);
 if(ld<=0n||d<=0n||4n*ld<l[0][0]||4n*d<D[0][0]||t.some(x=>bl(x)<=0n||4n*bl(x)<x[0][0]))return null;
 let L=mul(pw(pt(ld),2),pt(d)),W=mul(pt(bu(ji)),sq(div(mul(pt(bu(t[0])),pt(bu(t[1]))),pt(bl(t[2]))))),
 T1=pt(bu(bm(j0,bpolyeval(a.slice(0,2),l)))),T3=pt(bu(bm(j0,bpolyeval(a,l))));
 return mul(pt(bu(tg(g,i))),div(add(div(mul(F(9),add(W,T3)),L),add(W,T1)),mul(L,sq(pt(d)))))[1];
}
function dpointFR(c,q){
 let g=pointgeom(c,q),dg={ts:g.ts.map(dbi),pins:g.pins.map(a=>a.map(dbi))},out=[],stats=[];
 for(let i=0;i<3;i++){let j=(i+1)%3,k=(i+2)%3;
 let [a,n]=dint1(u=>bRpoly(u,g,i,j,k),u=>dRpoly(u,dg,i,j,k));dsum(out,a);stats.push(n);
 let [la,ln]=dint2((l,u)=>bRnear(l,u,g,i,j,k),(l,u)=>dRnear(l,u,dg,i,j,k),0n,lR[0]);dsum(out,la);stats.push(ln);
 let [b,m]=dint2((l,u)=>bRfar(l,u,orig(l,u,g,i,j,k,true),B(one),B(one),g,i,j,k),(l,u)=>dRfar(l,u,dorig(l,u,dg,i,j,k),oo,oo,dg,i,j,k),lR[0],Q/2n);
 dsum(out,b);stats.push(m);
 for(let swap of [false,true])for(let sec of [false,true]){
 let [r,p]=dint2((x,z)=>{let A=corner(x,z,g,i,j,k,swap,sec,true);return bRfar(A.l,A.u,A.t,A.ji,sec?bm(B(two),bm(x,z)):x,g,i,j,k);},
 (x,z)=>{let A=dcorner(x,z,dg,i,j,k,swap,sec);return dRfar(A.l,A.u,A.t,A.ji,sec?dmu(dd2,dmu(x,z)):x,dg,i,j,k);},0n,Q/2n);
 dsum(out,r);stats.push(p);}
 text({sector:i,after:dfinish(out),stats:stats.slice(-7)});
 }
 return [dfinish(out),stats];
}
function jgeomD(u,g,j,k){
 let v=js(jmu(j2,u),jo),D=ja(jqp(v,2),jmu(jmu(u,js(jo,u)),g.D[3-j-k]));if(D[0][0]<=0)throw "angular";return D;
}
const jwt0=(a)=>jqr(jdi(jmu(a[0],a[1]),a[2]));
function jorig(l,u,g,i,j,k){
 let r=js(jo,l),t=g.ts.map(x=>jmu(r,x));t[j]=ja(t[j],jmu(l,u));t[k]=ja(t[k],jmu(l,js(jo,u)));return t;
}
function jcorner(x,z,g,i,j,k,swap,second){
 let a=second?jqp(z,2):z, r=second?jmu(x,a):x,v=second?x:jmu(x,a),l=js(jo,r),u=swap?js(jo,v):v;
 let near=swap?k:j,far=swap?j:k;let t=[];
 t[i]=g.ts[i];t[near]=second?ja(jmu(a,g.ts[near]),l):ja(g.ts[near],jmu(l,a));t[far]=ja(jmu(r,g.ts[far]),jmu(l,js(jo,v)));
 let ji=jqp(x,(i===2||near===2)?1:2);if(second)ji=jmu(j2,jmu(ji,jqp(z,i===2?0:2)));return {l,u,t,ji};
}
const jpoly=(a,b)=>{let c=Array.from({length:a.length+b.length-1},()=>j0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=ja(c[i+j],jmu(a[i],b[j]));return c;};
const jpolyeval=(p,x)=>p.reduceRight((s,a)=>ja(a,jmu(s,x)),j0);

const jpladd=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>ja(a[i]??j0,b[i]??j0));
const jplmulSc=(a,t)=>a.map(x=>jmu(x,t));
function jprep(g){
 g.P=[];g.D=[0,1,2].map(i=>{let j=(i+1)%3,k=(i+2)%3;return ja(jqp(ja(g.pins[j][0],g.pins[k][0]),2),jqp(ja(g.pins[j][1],g.pins[k][1]),2));});
 for(let i=0;i<3;i++){
 let j=(i+1)%3,k=(i+2)%3,dx=g.ts.map(x=>[jn(x),j0]);dx[j][1]=jo;dx[k][0]=ja(dx[k][0],jo);dx[k][1]=jn(jo);
 let rr=dx.map((a,j)=>a.map(x=>jdi(x,g.ts[j]))), H=[];
 for(let n=0;n<3;n++){let t=[j0];for(let k=0;k<3;k++){
 let p=[jo];for(let z=0;z<=n;z++)p=jpoly(p,rr[k]);
 let w=JFD((k===2?-1:1)*(n%2?-1:1),2);t=jpladd(t,jplmulSc(p,w));}H.push(t);}
 let A=[[jwt0(g.ts)]];
 for(let n=1;n<=3;n++){let t=[j0];for(let k=0;k<n;k++)t=jpladd(t,jpoly(H[k],A[n-1-k]));A.push(jplmulSc(t,JFD(1,n)));}
 let N=[];
 for(let m of [1,3]){
 let ex=Array.from({length:2*m+1},()=>[j0]);for(let n=0;n<=m;n++)for(let p=0;p<=m;p++)ex[n+p]=jpladd(ex[n+p],jpoly(A[n],A[p]));
 let yy=[];for(let n=m+1;n<=2*m+1;n++){
 let s=jpladd(jplmulSc(ex[n]??[j0],g.ts[2]),jpoly(ex[n-1],dx[2])).map(jn);
 if(n===2)s=jpladd(s,jpoly(dx[0],dx[1]));yy.push(s);}
 N.push(yy);}
 g.P.push({A,N});}
 return g;
}
function jcoef(u,g,i,j,k){return {a:g.P[i].A.map(x=>jpolyeval(x,u))};}
function jnumpoly(a,dx,g,si){
 let m=1+2*si, T=a.slice(0,m+1),p=jpoly(jpoly(T,T),[g.ts[2],dx[2]]).slice(m+1).map(jn);
 if(!si)p[0]=ja(p[0],jmu(dx[0],dx[1]));return [T,p];}
function jRpoly(u,g,i,j,k){
 let {a}=jcoef(u,g,i,j,k),D=jgeomD(u,g,j,k),rt=jqr(D),lg=jmu(jh,jlog(D));
 let r3=ja(jn(a[0]),jmu(lg,a[1]));
 let r5=ja(ja(jmu(JFD(-1,3),a[0]),jmu(jn(jh),a[1])),ja(jn(a[2]),jmu(lg,a[3])));
 return jmu(g.ts[i],jdi(js(jdi(jmu(JFD(9),r5),D),r3),jmu(D,rt)));
}
function jRnear(l,u,g,i,j,k){
 let {a}=jcoef(u,g,i,j,k),t=jorig(l,u,g,i,j,k),D=jgeomD(u,g,j,k),W=jwt0(t),zz=[];
 for(let si=0;si<2;si++){let T=a.slice(0,2+2*si),p=g.P[i].N[si].map(x=>jpolyeval(x,u));zz.push(jdi(jpolyeval(p,l),jmu(t[2],ja(W,jpolyeval(T,l)))));}
 return jmu(g.ts[i],jdi(js(jdi(jmu(JFD(9),zz[1]),D),zz[0]),jmu(D,jqr(D))));
}
function jRfar(l,u,t,ji,j0,g,i,j,k){
 let {a}=jcoef(u,g,i,j,k),D=jgeomD(u,g,j,k),L=jmu(jqp(l,2),D),W=jmu(ji,jwt0(t)), 
 t1=jmu(j0,jpolyeval(a.slice(0,2),l)),t3=jmu(j0,jpolyeval(a,l));
 return jmu(g.ts[i],jdi(js(jdi(jmu(JFD(9),js(W,t3)),L),js(W,t1)),jmu(L,jqr(D))));
}

const DEG=5;

const IND=[];for(let d=0;d<=DEG;d++)for(let i=d;i>=0;i--)IND.push([i,d-i]);
const ix=(c,q)=>IND.findIndex(a=>a[0]===c&&a[1]===q);
const PR=IND.map(([c,q])=>IND.flatMap(([x,y],i)=>{let j=ix(c-x,q-y);return j<0?[]:[[i,j]];}));
const ZERO=[0,0],Jconst=a=>Object.assign([a,...Array(IND.length-1).fill(ZERO)],{k:true}),JFD=(a,b=1)=>Jconst(FD(a,b)),jo=Jconst(oo),jh=Jconst(hh),j2=Jconst(dd2),j0=Jconst(ZERO);
const ja=(a,b)=>a.k&&b.k?Jconst(da(a[0],b[0])):a.map((x,i)=>{let y=b[i];return y[0]===0&&y[1]===0?x:x[0]===0&&x[1]===0?y:da(x,y);}),jn=a=>a.k?Jconst(dn(a[0])):a.map(dn),js=(a,b)=>ja(a,jn(b));
function jmu(a,b){if(a.k&&b.k)return Jconst(dmu(a[0],b[0]));if(a.k||b.k){let x=a.k?a[0]:b[0],y=a.k?b:a;return y.map(z=>jnon(z)&&jnon(x)?dmu(z,x):ZERO);}return PR.map(l=>{let s=ZERO;for(let [i,j] of l){let x=a[i],y=b[j];if((x[0]===0&&x[1]===0)||(y[0]===0&&y[1]===0))continue;let w=dmu(x,y);s=(s===ZERO)?w:da(s,w);}return s;});}
const jqp=(a,n)=>{let z=jo;while(n--)z=jmu(z,a);return z;};
function jcompose(a,coeff){let z=a.slice();z[0]=ZERO;let p=jo,out=Jconst(coeff[0]);
 for(let n=1;n<coeff.length;n++){p=jmu(p,z);out=ja(out,p.map(x=>dmu(coeff[n],x)));}return out;}
const dSq=a=>dqp(a,2);

const jnon=a=>a[0]!==0||a[1]!==0;
function jdi(a,b){if(b.k){if(a.k)return Jconst(ddi(a[0],b[0]));return a.map(z=>jnon(z)?ddi(z,b[0]):ZERO);}
 let r=[ddi(a[0],b[0])];for(let k=1;k<IND.length;k++){
 let x=a[k];for(let [i,j] of PR[k])if(i!==0&&jnon(b[i])&&jnon(r[j]))x=ds(x,dmu(b[i],r[j]));
 r.push(jnon(x)?ddi(x,b[0]):ZERO);}return r;
}
function jqr(a){if(a.k)return Jconst(dqr(a[0]));let out=[dqr(a[0])],y=dmu(dd2,out[0]);
 for(let k=1;k<IND.length;k++){let x=a[k];
 for(let [i,j] of PR[k])if(i&&j&&jnon(out[i])&&jnon(out[j]))x=ds(x,dmu(out[i],out[j]));
 out.push(jnon(x)?ddi(x,y):ZERO);}return out;}
const dg=IND.map(x=>x[0]+x[1]);
function jlog(a){if(a.k)return Jconst(dlog(a[0]));let b=jdi(jo,a),out=[dlog(a[0])];
 for(let k=1;k<IND.length;k++){let x=ZERO;
 for(let [i,j] of PR[k])if(i&&jnon(a[i])&&jnon(b[j]))x=da(x,dmu(dmu(FD(dg[i]),a[i]),b[j]));
 out.push(jnon(x)?ddi(x,FD(dg[k])):ZERO);}return out;}
function jgeom(ci,qi){
 let C=Jconst(dbi(ci)),QJ=Jconst(dbi(qi));C[ix(1,0)]=oo;QJ[ix(0,1)]=oo;C.k=QJ.k=false;
 let d0=sq(sub(one,pw(ci,2))), end=div(ci,d0),theta=sub(mul(half,PI),I(atSeries(pt(end[0]),-1),atSeries(pt(end[1]),-1))),phi=mul(qi,theta),co=dbi(sinc(phi,true)),si=dbi(sinc(phi,false));
 let D=jqr(js(jo,jqp(C,2))),D0=D[0],C0=C[0];

 let f=[oo],tp=[dbi(theta)],A=dSq(D0),B=dn(ddi(dmu(dd2,C0),A)),D2=dn(ddi(oo,A));
 for(let k=0;k<DEG-1;k++){let x=da(dmu(dmu(FD(-2*k-1,2),B),f[k]),dmu(dmu(FD(-k),D2),f[k-1]??ZERO));f.push(ddi(x,FD(k+1)));}
 for(let k=1;k<=DEG;k++)tp.push(dn(ddi(f[k-1],dmu(D0,FD(k)))));
 let T=jcompose(C,tp),PH=jmu(QJ,T),cp=[],sp=[],fact=1;
 for(let k=0;k<=DEG;k++){if(k)fact*=k;let w=k%4;
 cp.push(dmu(w===0?co:w===1?dn(si):w===2?dn(co):si,FD(1,fact)));
 sp.push(dmu(w===0?si:w===1?co:w===2?dn(si):dn(co),FD(1,fact)));}
 let cm=jcompose(PH,cp),sn=jcompose(PH,sp);
 let r=jdi(C,ja(C,cm)),S=js(jo,r),Z=jdi(jmu(r,sn),D);
 return {ts:[jmu(jh,js(S,Z)),jmu(jh,ja(S,Z)),r],pins:[[C,D],[C,jn(D)],[jn(cm),sn]]};
}
const jsum=(a,v)=>{let j=0;while(a[j]){v=ja(a[j],v);a[j]=null;j++;}a[j]=v;};
const jfin=a=>a.filter(x=>x).reduce(ja,j0);
const jt=dst.map(Jconst),jw=dwt.map(Jconst), JR=512;
const je=e=>IND.map(([i,j])=>{let x=du(e*JR**(i+j));return [-x,x];});
function jint1(bnd,val){
 let stack=[[0n,Q]],out=[],np=0;
 while(stack.length){
 let [a,b]=stack.pop(),p=bnd(panelBall(a,b)),m=mid(a,b);
 if(!p){if(m===a||m===b)throw "small 1d";stack.push([a,m],[m,b]);continue;}
 let width=Jconst(dbi(pt(b-a))),aa=Jconst(dbi(pt(a))),A=[];
 for(let i=0;i<KP;i++)jsum(A,jmu(jw[i],val(ja(aa,jmu(width,jt[i])))));
 let E=dbi([0n,mul(F(4n,3n**48n),[0n,p[0]])[1]])[1];jsum(out,jmu(width,ja(jfin(A),je(E))));np++;
 }
 return [jfin(out),np];
}
function jint2(bnd,val,x0=0n,x1=Q,y0=0n,y1=Q){
 let stack=[[x0,x1,y0,y1]],out=[],np=0;
 while(stack.length){
 let [a,b,c,d]=stack.pop(),p=bnd(panelBall(a,b),panelBall(c,d));
 if(p===null){let x=mid(a,b),y=mid(c,d);if(b-a>=d-c)stack.push([a,x,c,d],[x,b,c,d]);else stack.push([a,b,c,y],[a,b,y,d]);continue;}
 let X=Jconst(dbi(pt(b-a))),Y=Jconst(dbi(pt(d-c))),aa=Jconst(dbi(pt(a))),cc=Jconst(dbi(pt(c))),A=[],xs=jt.map(t=>ja(aa,jmu(X,t))),ys=jt.map(t=>ja(cc,jmu(Y,t)));
 for(let i=0;i<KP;i++){let t=[];for(let j=0;j<KP;j++)jsum(t,jmu(jw[j],val(xs[i],ys[j])));jsum(A,jmu(jw[i],jfin(t)));}
 let E=dbi([0n,mul(F(8n,3n**48n),[0n,p])[1]])[1];jsum(out,jmu(jmu(X,Y),ja(jfin(A),je(E))));np++;
 }
 return [jfin(out),np];
}
function jpointFR(c,q,items=[0,1,2]){
 let g=pointgeom(c,q), Jg=jprep(jgeom(c,q)),out=[],stats=[];
 g.rt=F(6,JR)[1];g.rp=[F(1,JR)[1],F(1,JR)[1],F(3,JR)[1]];
 for(const i of items){let j=(i+1)%3,k=(i+2)%3;
 let [a,n]=jint1(u=>bRpoly(u,g,i,j,k),u=>jRpoly(u,Jg,i,j,k));jsum(out,a);stats.push(n);
 let [la,ln]=jint2((l,u)=>bRnear(l,u,g,i,j,k),(l,u)=>jRnear(l,u,Jg,i,j,k),0n,lR[0]);jsum(out,la);stats.push(ln);
 let [b,m]=jint2((l,u)=>bRfar(l,u,orig(l,u,g,i,j,k,true),B(one),B(one),g,i,j,k),(l,u)=>jRfar(l,u,jorig(l,u,Jg,i,j,k),jo,jo,Jg,i,j,k),lR[0],Q/2n);
 jsum(out,b);stats.push(m);
 for(let swap of [false,true])for(let sec of [false,true]){
 let [r,p]=jint2((x,z)=>{let A=corner(x,z,g,i,j,k,swap,sec,true);return bRfar(A.l,A.u,A.t,A.ji,sec?bm(B(two),bm(x,z)):x,g,i,j,k);},
 (x,z)=>{let A=jcorner(x,z,Jg,i,j,k,swap,sec);return jRfar(A.l,A.u,A.t,A.ji,sec?jmu(j2,jmu(x,z)):x,Jg,i,j,k);},0n,Q/2n);
 jsum(out,r);stats.push(p);}
 text({sector:i,after:jfin(out),stats:stats.slice(-7)});
 }
 return [jfin(out),stats];
}



const who=Number(process.argv[2]);if(!Number.isInteger(who)||who<0||who>2)throw Error("Pass one sector number 0,1,2");const v=jpointFR(F(18501724,100000000),F(8464893,10000000),[who]);console.log(JSON.stringify({who,IND,jet:v[0],panels:v[1]}));
