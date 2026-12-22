const text=console.log;
const Q=1n<<96n, abs=x=>x<0n?-x:x, fl=(a,b)=>b<0n?fl(-a,-b):a<0n?-((-a+b-1n)/b):a/b, min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
const F=(a,b=1)=>[fl(BigInt(a)*Q,BigInt(b)),-fl(-BigInt(a)*Q,BigInt(b))], add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y));return [fl(min(p),Q),-fl(-max(p),Q)]}, div=(a,b)=>{if(b[0]<=0n&&b[1]>=0n)throw "div";let p=a.flatMap(x=>b.map(y=>fl(x*Q,y))),q=a.flatMap(x=>b.map(y=>-fl(-x*Q,y)));return [min(p),max(q)]}, isq=n=>{if(n<0n)throw "sqrt";if(n===0n)return n;let x=1n<<BigInt((n.toString(2).length+1)>>1);while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}, sq=a=>[isq(a[0]*Q),1n+isq(a[1]*Q)], pw=(a,n)=>{let r=F(1);while(n--)r=mul(r,a);return r}, show=a=>a.map(x=>Number(x)/Number(Q));


const I=(a,b)=>[a[0],b[1]], pt=(a)=>[a,a], one=F(1), two=F(2), half=F(1,2), powh=(x,k)=>k<0?div(one,sq(x)):mul(pw(x,k),sq(x)); // k=-1,0,1,2,3
const CF=Array.from({length:3},(_,s)=>{let a=[F(1)];for(let j=0;j<384;j++)a.push(mul(a[j],F((3-2*(s+1)+2*j)*(1+2*j),4*(j+1)*(j+2))));return a;});
const clamp=z=>[z[0]<0n?0n:z[0],z[1]>Q?Q:z[1]];

const Cct=[0,960736,3806023,8426519,14644661,22221488,30865828,40245484,50000000,59754516,69134172,77778512,85355339,91573481,96193977,99039264,100000000]; // rational Chebyshev-like nodes
const Gcd=(a,b)=>b?Gcd(b,a%b):a<0n?-a:a;
const Rat=(n,d=1n)=>{let g=Gcd(n,d)*(d<0n?-1n:1n);return [n/g,d/g];};
const Ra=(a,b)=>Rat(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),Rm=(a,b)=>Rat(a[0]*b[0],a[1]*b[1]);
const CW=Cct.map((ci,i)=>{let p=[Rat(1n)];for(let j=0;j<Cct.length;j++)if(i!==j){let a=Rat(-BigInt(Cct[j]),BigInt(ci-Cct[j])),b=Rat(100000000n,BigInt(ci-Cct[j])),v=[...p.map(x=>Rm(a,x)),Rat(0n)];for(let k=0;k<p.length;k++)v[k+1]=Ra(v[k+1],Rm(b,p[k]));p=v;}return p.reduce((a,b,j)=>Ra(a,Rm(b,Rat(1n,BigInt(j+1)))),Rat(0n));});
if(CW.some(x=>x[0]<0n)||CW.reduce(Ra,Rat(0n))[0]!==CW.reduce(Ra,Rat(0n))[1])throw "quadrature weights";
function atSeries(t,sg){let t2=pw(t,2),z=F(0),x=t;for(let j=0;j<48;j++){z=add(z,mul(F(sg===1?1:(j%2?-1:1),2*j+1),x));x=mul(x,t2);}let e=F(1,10n**34n)[1];return add(z,[-e,e]);}
const PI=sub(mul(F(16),atSeries(F(1,5),-1)),mul(F(4),atSeries(F(1,239),-1))), LOG2=mul(F(2),atSeries(F(1,3),1));
function logNeg(w){let k=0,v=w;while(v[1]<Q||v[0]<Q/2n){if(v[0]>=Q/2n)break;v=mul(two,v);k++;}return sub(mul(F(k),LOG2),mul(F(2),atSeries(div(sub(v,one),add(v,one)),1)));}
const HCache=new Map();
function newHPoint(z){
 let key=z[0].toString();if(HCache.has(key))return HCache.get(key);
 let w=sub(one,z), h1,h2,h3;
 if(w[0]===0n){h1=div(F(4),PI);h2=div(mul(F(2),h1),F(3));h3=mul(F(4,5),h2);}
 else {
 let ln=logNeg(w), dn=sub(mul(F(4),LOG2),F(4)),c=one,r=one,hs=F(0),ds=F(0);
 let n=0;while(n<48){if(n>=6 && mul(F(400*(n+1)),r)[1]<F(1,10n**15n)[0])break;let q=mul(c,r),f=add(dn,ln);ds=add(ds,mul(q,f));hs=add(hs,mul(div(mul(q,w),F(n+1)),add(f,F(1,n+1))));dn=add(dn,F(2,(n+1)*(2*n+3)));c=mul(c,F((2*n+3)**2,4*(n+1)**2));r=mul(r,w);n++;}
 let err=F(1,10n**13n)[1];
 h1=div(sub(F(4),add(hs,[-err,err])),PI);
 let wd=div(mul(w,add(ds,[-err,err])),PI);
 h2=div(add(mul(sub(F(3),z),h1),mul(two,mul(z,wd))),F(3));
 h3=mul(F(2,5),add(mul(sub(F(3),z),h2),mul(half,mul(sub(z,one),h1))));
 }
 let out=[h1,h2,h3];HCache.set(key,out);return out;
}
function hyper(z,s){z=clamp(z);if(z[0]>=F(3,5)[1]){let A=newHPoint(pt(z[s===1?0:1]))[s-1],B=newHPoint(pt(z[s===1?1:0]))[s-1];return [A[0],B[1]];} // s=1,2,3; monotonic (integral representation)
 const coeff=CF[s-1],nn=z[1]<F(3,5)[0]?56:384; const calc=t=>{let a=coeff[nn];for(let j=nn-1;j>=0;j--)a=add(coeff[j],mul(t,a));return a;};
 const z0=pt(z[0]),z1=pt(z[1]), a=calc(s===1?z0:z1),b=calc(s===1?z1:z0);
 const powfast=(x,n)=>{let r=one;while(n){if(n&1)r=mul(r,x);n>>=1;if(n)x=mul(x,x);}return r;};
 const e0=nn===56?F(1,1000000000000)[1]:s===1?F(1,1152)[1]:s===2?F(1,6*384*384)[1]:F(1,384*384)[1];
 const err=mul([0n,e0],powfast(pt(z[1]),nn+1))[1];
 return [a[0]-(s===1?0n:err),b[1]+(s===1||s===3?err:0n)];
}
const J=x=>[x,F(0),F(0)], X=x=>[x,one,F(0)], ja=(a,b)=>a.map((v,i)=>add(v,b[i])),jn=a=>a.map(neg),js=(a,b)=>ja(a,jn(b)), jm=(a,b)=>a.map((_,i)=>Array.from({length:i+1},(_,j)=>mul(a[j],b[i-j])).reduce(add,F(0)));
const jf=(a,f,d,e)=>[f,mul(d,a[1]),add(mul(d,a[2]),mul(e,pw(a[1],2)))], ji=a=>{let v=div(one,a[0]);return jf(a,v,neg(pw(v,2)),pw(v,3));}, jq=a=>{let v=sq(a[0]);return jf(a,v,div(half,v),neg(div(F(1,8),pw(v,3))));},jd=(a,b)=>jm(a,ji(b)),jp=(a,n)=>{let z=J(one);while(n--)z=jm(z,a);return z;};
const jph=(a,k)=>k<0?ji(jq(a)):jm(jp(a,k),jq(a));
const jH=(z,s)=>{z[0]=clamp(z[0]);if(z[1][0]===0n&&z[1][1]===0n&&z[2][0]===0n&&z[2][1]===0n)return J(hyper(z[0],s));let az=sub(one,z[0]), a=F(3-2*s,2),  b=sub(a,one),u=div(one,az), d=mul(a,jph(J(az),-1)[0]); // coarse derivative bounds below
let md=s===1?div(F(1),sq(az)):F(2),me=s===1?div(F(1),az):s===2?div(F(1),sq(az)):F(2);
let range=J(hyper(z[0],s));return jf(z,range[0],[-md[1],md[1]],[-me[1],me[1]]);};
function jetMid(p,t,s){
 let {c,d2,k,gc,ce}=p, u=jm(t,J(div(one,sq(two)))),u2=jp(u,2),v=js(J(one),u2),x=jm(J(c),v);
 let poly=J(F(0));for(let j=s-1;j>=0;j--)poly=ja(J(ce[j]),jm(poly,jp(v,2)));poly=jm(poly,J(gc));
 let gx=jd(jph(ja(J(add(one,c)),x),k),jq(ja(J(c),x)));
 let gu=ja(jm(u,js(jm(J(half),gx),poly)),jd(jm(J(half),jph(ja(J(one),jm(J(c),u2)),k)),J(sq(c))));
 let den=ja(J(d2),jp(x,2)), H=jd(jH(jd(J(d2),den),s),jq(den));
 return jm(J(mul(sq(two),c)),jd(jm(gu,H),jp(x,2*s)));
}
function jetOuter(p,t,s){
 let {c,d2,k,gc,ce}=p,w=jd(t,J(c)),w2=jp(w,2), poly=J(F(0));
 for(let j=0;j<s;j++)poly=ja(J(div(ce[j],pw(c,2*j))),jm(poly,w2));poly=jm(J(gc),jm(w,poly));
 let gt=jd(jm(jm(J(half),w2),jph(ja(J(one),jm(J(add(one,c)),w)),k)),jq(ja(J(one),jm(J(c),w))));
 let z=ja(J(one),jm(J(d2),w2));
 return jd(jm(js(gt,poly),jH(jd(jm(J(d2),w2),z),s)),jm(J(c),jq(z)));
}
const DM=(c,N,s,Ninner=512)=>{const p=prepare(c,s);let a=F(0),b=F(0);
 for(let j=0;j<Ninner;j++){let v=I(F(j,Ninner),F(j+1,Ninner));a=add(a,mul(half,p.inner(mul(half,v))));}
 for(let j=0;j<N;j++){let v=I(F(j,N),F(j+1,N)),mid=F(2*j+1,2*N);
 let q=add(jetMid(p,X(v),s)[2],jetOuter(p,X(v),s)[2]),err=mul(F(1,12*N*N),F(1))[1],mag=max(q.map(abs));
 let E=-fl(-err*mag,Q);
 b=add(b,add(add(p.middle(mid),p.outer(mid)),[-E,E]));}
 return add(add(mul(F(2,Ninner),a),mul(F(2,N),b)),p.exact);};


const ph=(x,k)=>k<0?div(one,mul(pw(x,-k-1),sq(x))):mul(pw(x,k),sq(x));
const jph2=(x,k)=>k<0?ji(jm(jp(x,-k-1),jq(x))):jm(jp(x,k),jq(x));
const poly=(x,co)=>co.reduceRight((a,b)=>add(b,mul(x,a)),F(0));
const jpoly=(x,co)=>co.reduceRight((a,b)=>ja(J(b),jm(x,a)),J(F(0)));
function makeCur(c,s){
 let d2=sub(one,pw(c,2)), k=[-3,-1,1][s-1], C=s===1?[F(3,4)]:s===2?[F(-27,4),sub(mul(F(3),c),F(54)),F(-66)]:[F(0),mul(F(-45),c),F(270)];
 let gc=div(ph(add(one,c),k),sq(c)),base=[one], A=add(neg(half),mul(F(k),c)), B=mul(F(k),c);
 for(let n=0;n<2*(s+26);n++)base.push(div(add(mul(sub(A,mul(F(n),add(one,mul(two,c)))),base[n]),mul(sub(B,mul(F(n-1),c)),base[n-1]||F(0))),mul(F(n+1),add(one,c))));
 const uv=[poly(c,C),add(mul(C[1]??F(0),c),mul(two,mul(C[2]??F(0),pw(c,2)))),mul(C[2]??F(0),pw(c,2))];
 const co=n=>add(add(mul(base[n],uv[0]),mul(base[n-1]??F(0),uv[1])),mul(base[n-2]??F(0),uv[2]));
 const ce=Array.from({length:s},(_,j)=>co(2*j));
 let sTail=add(add([0n,max(uv[0].map(abs))],mul(F(3,4),[0n,max(uv[1].map(abs))])),mul(F(9,16),[0n,max(uv[2].map(abs))]));
 const tail=mul(sTail,mul(mul(F(72,5),pw(F(4,3),2*s)),pw(F(2,3),52)))[1];
 const ib=Array.from({length:26},(_,j)=>co(2*(s+j)));
 let exact=neg(div(mul(F(4,2*s-1),mul(gc,ce[s-1])),mul(pw(c,2*s-2),d2)));
 return {c,d2,k,C,gc,ce,ib,tail,exact};
}
const CQ=(p,t,s,region)=>{
 let {c,d2,k,C,gc,ce,ib,tail}=p;
 const g=x=>jm(jpoly(x,C),jd(jph2(ja(J(one),x),k),jq(x)));
 const Gs=x=>{let den=ja(J(d2),jp(x,2));return jd(jH(jd(J(d2),den),s),jq(den));};
 if(region===0){
  let u=jm(J(half),t), u2=jp(u,2), q=ja(jpoly(u2,ib),J([-tail,tail]));
  return jm(J(div(mul(half,mul(c,gc)),pw(c,2*s))),jm(q,Gs(jm(J(c),u))));
 }
 if(region===1){
  let u=jm(J(div(one,sq(two))),t),u2=jp(u,2),v=js(J(one),u2),x=jm(J(c),v),lc=jm(J(c),u2),pol=jm(J(gc),jpoly(jp(v,2),ce));
  let gneg=jd(jm(J(half),jm(jph2(ja(J(one),lc),k),jpoly(lc,C))),J(sq(c))),
      gu=ja(jm(u,js(jm(J(half),g(ja(J(c),x))),pol)),gneg);
  return jm(J(mul(sq(two),c)),jd(jm(gu,Gs(x)),jp(x,2*s)));
 }
 let w=jd(t,J(c)),w2=jp(w,2),pol=J(F(0));
 for(let j=0;j<s;j++)pol=ja(J(div(ce[j],pw(c,2*j))),jm(pol,w2));pol=jm(J(gc),jm(w,pol));
 const CP=Array.from({length:3},(_,j)=>uvC(C,c,j));
 let gterm=jd(jm(jm(J(half),jp(w,2*s-3-k)),jm(jph2(ja(J(one),jm(J(add(one,c)),w)),k),jpoly(w,CP))),jq(ja(J(one),jm(J(c),w))));
 let z=ja(J(one),jm(J(d2),w2));
 return jd(jm(js(gterm,pol),jH(jd(jm(J(d2),w2),z),s)),jm(J(c),jq(z)));
};
function uvC(C,c,j){ // coefficients of w^2 P(c+1/w)
 return j===0?(C[2]??F(0)):j===1?add(C[1]??F(0),mul(two,mul(c,C[2]??F(0)))):poly(c,C);
}

function CV(p,t,s,r){
 let {c,d2,k,C,gc,ce,ib,tail}=p;
 const den=x=>add(d2,pw(x,2)),GG=x=>div(hyper(div(d2,den(x)),s),sq(den(x)));
 const g=x=>mul(poly(x,C),div(ph(add(one,x),k),sq(x)));
 if(r===0){let u=mul(half,t);return mul(div(mul(half,mul(c,gc)),pw(c,2*s)),mul(add(poly(pw(u,2),ib),[-tail,tail]),GG(mul(c,u))));}
 if(r===1){let u=div(t,sq(two)),u2=pw(u,2),v=sub(one,u2),x=mul(c,v),lc=mul(c,u2);
 let pn=div(mul(mul(half,ph(add(one,lc),k)),poly(lc,C)),sq(c));
 let gu=add(mul(u,sub(mul(half,g(add(c,x))),mul(gc,poly(pw(v,2),ce)))),pn);
 return mul(mul(sq(two),c),div(mul(gu,GG(x)),pw(x,2*s)));}
 let w=div(t,c),w2=pw(w,2),pol=F(0);for(let j=0;j<s;j++)pol=add(div(ce[j],pw(c,2*j)),mul(pol,w2));pol=mul(gc,mul(w,pol));
 let CP=Array.from({length:3},(_,j)=>uvC(C,c,j));
 let gt=div(mul(mul(half,pw(w,2*s-3-k)),mul(ph(add(one,mul(add(one,c),w)),k),poly(w,CP))),sq(add(one,mul(c,w))));
 let z=add(one,mul(d2,w2));
 return div(mul(sub(gt,pol),hyper(div(mul(d2,w2),z),s)),mul(c,sq(z)));
}
function curFast(c,N){
 const ps=[1,2,3].map(s=>makeCur(c,s)),T0=F(1,16384),ww=CW.map(z=>F(z[0],z[1])),tt=Cct.map(z=>F(z,100000000)),A=ps.map((p,i)=>mul(T0,CV(p,I(F(0),T0),i+1,0))),B=ps.map(()=>F(0));
 for(let r=0;r<14;r++)for(let j=0;j<24;j++){
 let b=F(1n,24n*2n**BigInt(r+1)),a=mul(F(24+j),b);
 for(let l=0;l<tt.length;l++){let t=add(a,mul(b,tt[l])),w=mul(b,ww[l]);for(let i=0;i<3;i++)A[i]=add(A[i],mul(w,CV(ps[i],t,i+1,0)));}}
 for(let j=0;j<N;j++)for(let l=0;l<tt.length;l++){let t=div(add(F(j),tt[l]),F(N));for(let i=0;i<3;i++)B[i]=add(B[i],mul(ww[l],add(CV(ps[i],t,i+1,1),CV(ps[i],t,i+1,2))));}
 let e=mul(F(8n*10n**13n),add(add(pw(F(1,12),17),pw(F(8,N),17)),pw(F(10,N),17)))[1];
 return ps.map((p,i)=>add(add(p.exact,mul(two,add(A[i],div(B[i],F(N))))),[-e,e])).reduce(add,F(0));
}

let nd=[F(0),F(1,4),F(1,2),F(3,4),F(1)],L=0n;
for(let j=0;j<2048;j++){let v=I(F(j,2048),F(j+1,2048)),z=0n;for(let a=0;a<5;a++){let b=one;for(let k=0;k<5;k++)if(k!==a)b=mul(b,div(sub(v,nd[k]),sub(nd[a],nd[k])));z+=max(b.map(abs));}L=max([L,z]);}
let R=F(0);
for(let j=145289;j<=145293;j++){let v=curFast(F(j,1000000),192);text({j,z:v.map(String)});let e=max(sub(v,F(-81,1000)).map(abs));R=[0n,max([R[1],e])];}
let r=F(1,5000),E=div(mul(F(10n**14n),pw(r,5)),sub(one,r)),upper=add(F(-81,1000),add(mul([0n,L],R),mul(add(one,[0n,L]),E)));
if(upper[1]>=0n)throw "curvature not negative";
text({upper:String(upper[1]),L:String(L),dev:R.map(String)});

