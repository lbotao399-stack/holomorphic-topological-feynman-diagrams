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
function prepare(c,s){
 const d2=sub(one,mul(c,c)), k=2*s-3;
 const g=v=>div(powh(add(one,v),k),sq(v));
 const gc=g(c), co=[one], A=add(neg(half),mul(F(k),c)), B=mul(F(k),c);
 for(let n=0;n<2*(s+40)-1;n++)co.push(div(add(mul(sub(A,mul(F(n),add(one,mul(two,c)))),co[n]),mul(sub(B,mul(F(n-1),c)),co[n-1]||F(0))),mul(F(n+1),add(one,c))));
 const tail=mul(mul(F(72,5),pw(F(4,3),2*s)),pw(F(2,3),80))[1]; 
 const ce=Array.from({length:s},(_,j)=>co[2*j]), cs=pw(c,2*s);
 function Gs(x){let z=add(d2,mul(x,x));return div(hyper(div(d2,z),s),sq(z));}
 function inner(u){let u2=pw(u,2), q=F(0);for(let j=39;j>=0;j--)q=add(co[2*(s+j)],mul(q,u2));return mul(c,mul(div(gc,cs),mul(add(q,[-tail,tail]),Gs(mul(c,u)))));}
 function middle(t){let u=mul(t,div(one,sq(two))),u2=pw(u,2),v=sub(one,u2),x=mul(c,v);let poly=F(0);for(let j=s-1;j>=0;j--)poly=add(ce[j],mul(poly,pw(v,2)));poly=mul(poly,gc);let gu=add(mul(u,sub(mul(half,g(add(c,x))),poly)),div(mul(half,powh(add(one,mul(c,u2)),k)),sq(c)));return mul(mul(sq(two),c),div(mul(gu,Gs(x)),pw(x,2*s)));}
 function outer(t){let w=div(t,c),w2=pw(w,2);let poly=F(0);for(let j=0;j<s;j++)poly=add(div(ce[j],pw(c,2*j)),mul(poly,w2));poly=mul(gc,mul(w,poly));let gterm=div(mul(mul(half,w2),powh(add(one,mul(add(one,c),w)),k)),sq(add(one,mul(c,w))));let z=add(one,mul(d2,w2));return div(mul(sub(gterm,poly),hyper(div(mul(d2,w2),z),s)),mul(c,sq(z)));}
 let exact=neg(div(mul(F(4,2*s-1),mul(gc,ce[s-1])),mul(pw(c,2*s-2),d2)));
 return {inner,middle,outer,exact,c,d2,k,gc,ce};
}
const D=(c,N,s)=>{const p=prepare(c,s);let a=F(0);for(let j=0;j<N;j++){let v=I(F(j,N),F(j+1,N));a=add(a,add(mul(half,p.inner(mul(half,v))),add(p.middle(v),p.outer(v))));}return add(mul(F(2,N),a),p.exact);};

const J=x=>[x,F(0),F(0)], X=x=>[x,one,F(0)], ja=(a,b)=>a.map((v,i)=>add(v,b[i])),jn=a=>a.map(neg),js=(a,b)=>ja(a,jn(b)), jm=(a,b)=>a.map((_,i)=>Array.from({length:i+1},(_,j)=>mul(a[j],b[i-j])).reduce(add,F(0)));
const jf=(a,f,d,e)=>[f,mul(d,a[1]),add(mul(d,a[2]),mul(e,pw(a[1],2)))], ji=a=>{let v=div(one,a[0]);return jf(a,v,neg(pw(v,2)),pw(v,3));}, jq=a=>{let v=sq(a[0]);return jf(a,v,div(half,v),neg(div(F(1,8),pw(v,3))));},jd=(a,b)=>jm(a,ji(b)),jp=(a,n)=>{let z=J(one);while(n--)z=jm(z,a);return z;};
const jph=(a,k)=>k<0?ji(jq(a)):jm(jp(a,k),jq(a));
const jH=(z,s)=>{z[0]=clamp(z[0]);if(z[1][0]===0n&&z[1][1]===0n&&z[2][0]===0n&&z[2][1]===0n)return J(hyper(z[0],s));let az=sub(one,z[0]), a=F(3-2*s,2),  b=sub(a,one),u=div(one,az), d=mul(a,jph(J(az),-1)[0]); // coarse derivative bounds below
let md=s===1?div(F(1,3),sq(az)):s===2?F(1,4):F(2),me=s===1?div(F(1,3),az):s===2?div(F(1,3),sq(az)):F(2);
let range=J(hyper(z[0],s));return jf(z,range[0],[-md[1],md[1]],[-me[1],me[1]]);};
function jetMid(p,t,s){
 let {c,d2,k,gc,ce}=p, u=jm(t,J(div(one,sq(two)))),u2=jp(u,2),v=js(J(one),u2),x=jm(J(c),v);
 let poly=J(F(0));for(let j=s-1;j>=0;j--)poly=ja(J(ce[j]),jm(poly,jp(v,2)));poly=jm(poly,J(gc));
 let gx=jd(jph(ja(J(add(one,c)),x),k),jq(ja(J(c),x)));
 let gu=ja(jm(u,js(jm(J(half),gx),poly)),jd(jm(J(half),jph(ja(J(one),jm(J(c),u2)),k)),J(sq(c))));
 let den=ja(J(d2),jp(x,2)), H=jd(jH(js(J(one),jd(jp(x,2),den)),s),jq(den));
 return jm(J(mul(sq(two),c)),jd(jm(gu,H),jp(x,2*s)));
}
function jetOuter(p,t,s){
 let {c,d2,k,gc,ce}=p,w=jd(t,J(c)),w2=jp(w,2), poly=J(F(0));
 for(let j=0;j<s;j++)poly=ja(J(div(ce[j],pw(c,2*j))),jm(poly,w2));poly=jm(J(gc),jm(w,poly));
 let gt=jd(jm(jm(J(half),w2),jph(ja(J(one),jm(J(add(one,c)),w)),k)),jq(ja(J(one),jm(J(c),w))));
 let z=ja(J(one),jm(J(d2),w2));
 return jd(jm(js(gt,poly),jH(js(J(one),ji(z)),s)),jm(J(c),jq(z)));
}
const DM=(c,N,s,Ninner=512)=>{const p=prepare(c,s);let a=F(0),b=F(0);
 for(let j=0;j<Ninner;j++){let v=I(F(j,Ninner),F(j+1,Ninner));a=add(a,mul(half,p.inner(mul(half,v))));}
 for(let j=0;j<N;j++){let v=I(F(j,N),F(j+1,N)),mid=F(2*j+1,2*N);
 let q=add(jetMid(p,X(v),s)[2],jetOuter(p,X(v),s)[2]),err=mul(F(1,12*N*N),F(1))[1],mag=max(q.map(abs));
 let E=-fl(-err*mag,Q);
 b=add(b,add(add(p.middle(mid),p.outer(mid)),[-E,E]));}
 return add(add(mul(F(2,Ninner),a),mul(F(2,N),b)),p.exact);};



function jetPack(p,s){let {c,d2,gc,ce}=p; // recompute normalized Taylor coefficients
 let k=2*s-3,co=[one],A=add(neg(half),mul(F(k),c)),B=mul(F(k),c);
 for(let n=0;n<2*(s+24)-1;n++)co.push(div(add(mul(sub(A,mul(F(n),add(one,mul(two,c)))),co[n]),mul(sub(B,mul(F(n-1),c)),co[n-1]||F(0))),mul(F(n+1),add(one,c))));
 const E=mul(mul(F(16*48*48),pw(F(4,3),2*s)),pw(F(2,3),48))[1];
 return t=>{let u=jm(J(half),t),u2=jp(u,2),qq=J(F(0));for(let j=23;j>=0;j--)qq=ja(J(co[2*(s+j)]),jm(qq,u2));qq=ja(qq,[[-E,E],[-E,E],[-E,E]]);
 let Z=ja(J(d2),jp(jm(J(c),u),2));
 return jm(J(div(mul(half,mul(c,gc)),pw(c,2*s))),jd(jm(qq,jH(js(J(one),jd(jp(jm(J(c),u),2),Z)),s)),jq(Z)));};
}
const Prec=(c,N,s)=>{const p=prepare(c,s),inr=jetPack(p,s);let a=F(0);
 for(let j=0;j<N;j++){
 let v=I(F(j,N),F(j+1,N)),mid=F(2*j+1,2*N);
 let q=add(jetMid(p,X(v),s)[2],jetOuter(p,X(v),s)[2]),m=add(p.middle(mid),p.outer(mid));
 if(j){q=add(q,inr(X(v))[2]);m=add(m,mul(half,p.inner(mul(half,mid))));}
 else m=add(m,mul(half,p.inner(mul(half,v))));
 let E=mul(F(1,12*N*N),[0n,max(q.map(abs))])[1];a=add(a,add(m,[-E,E]));}
 return add(mul(F(2,N),a),p.exact);
};


const fastQ=(c,N,S)=>{const ps=[1,2,3].slice(0,S).map(s=>prepare(c,s)),out=ps.map(p=>p.exact),A=out.map(()=>F(0));
 const numF=c0=>F(BigInt(c0),100000000n), cells=[];
 for(let r=0;r<14;r++)for(let j=0;j<24;j++)cells.push([F(BigInt(24+j),24n*2n**BigInt(r+1)),F(1n,24n*2n**BigInt(r+1))]);
 let t0=F(1,16384);
 for(let i=0;i<S;i++)A[i]=add(A[i],mul(mul(half,t0),ps[i].inner(mul(half,I(F(0),t0)))));
 for(let [a,b] of cells)for(let l=0;l<Cct.length;l++){
 let t=add(a,mul(b,numF(Cct[l]))),w=mul(b,F(CW[l][0],CW[l][1]));
 for(let i=0;i<S;i++)A[i]=add(A[i],mul(mul(half,w),ps[i].inner(mul(half,t))));}
 let B=out.map(()=>F(0));for(let j=0;j<N;j++)for(let l=0;l<Cct.length;l++){
 let t=F(BigInt(j)*100000000n+BigInt(Cct[l]),100000000n*BigInt(N)),w=F(CW[l][0],CW[l][1]);
 for(let i=0;i<S;i++)B[i]=add(B[i],mul(w,add(ps[i].middle(t),ps[i].outer(t))));}
 const E0=mul(F(8*10**9),pw(F(1,12),17)),E1=mul(F(8n*10n**13n),add(pw(F(8,N),17),pw(F(10,N),17))),e=add(E0,E1)[1];
 return out.map((v,i)=>add(add(v,mul(two,A[i])),add(mul(F(2,N),B[i]),[-e,e])));
};


const ISD=60;
const ipzero=()=>Array.from({length:ISD+1},()=>F(0));
const ipconst=(a)=>{let z=ipzero();z[0]=a;return z;};
const ipadd=(a,b)=>a.map((v,i)=>add(v,b[i]));
const ipsc=(a,t)=>a.map(v=>mul(v,t));
const ipmul=(a,b)=>a.map((_,i)=>{let q=F(0);for(let j=0;j<=i;j++)q=add(q,mul(a[j],b[i-j]));return q;});
const ipshift=(a,p)=>a.map((_,i)=>i>=p?a[i-p]:F(0));
const ipbin=(h,p)=>{let a=[one];for(let j=0;j<ISD;j++)a.push(mul(a[j],mul(h,div(sub(neg(p),F(j)),F(j+1)))));return a;};
function innerBoth(c){
 const d2=sub(one,mul(c,c)),h=div(mul(c,c),d2),logh=neg(logNeg(h));
 const logp=ipzero();let hh=one;for(let j=1;j<=ISD;j++){hh=mul(hh,h);logp[j]=mul(F(j%2?1:-1,j),hh);}
 const wap=ipshift(ipsc(ipbin(h,one),h),1);
 let H=ipconst(F(4)),HL=ipzero(),G=ipzero(),GL=ipzero(),q=one,dc=sub(mul(F(4),LOG2),F(4)),hp=one;
 for(let l=1;l<=ISD;l++){
  hp=mul(hp,h);let a=ipshift(ipsc(ipbin(h,F(l)),hp),l),r=mul(q,F(1,l));
  let b=ipmul(a,ipadd(logp,ipconst(sub(dc,logh))));
  H=ipadd(H,ipsc(ipadd(b,ipsc(a,F(1,l))),neg(r)));HL=ipadd(HL,ipsc(a,r));
  G=ipadd(G,ipsc(b,q));GL=ipadd(GL,ipsc(a,neg(q)));
  q=mul(q,F((2*l+1)**2,4*l*l));dc=add(dc,F(2,l*(2*l+1)));
 }
 const rs=(H,G)=>ipsc(ipadd(ipmul(ipadd(ipconst(two),wap),H),ipsc(ipmul(ipadd(ipconst(one),ipsc(wap,neg(one))),G),two)),F(1,3));
 const Hd=ipbin(h,half), common=div(one,mul(PI,sq(d2)));
 return [1,2].map(s=>{
  const a=s===1?H:rs(H,G),b=s===1?HL:rs(HL,GL);
  const k=2*s-3, co=[one], A=add(neg(half),mul(F(k),c)),B=mul(F(k),c);
  for(let j=0;j<2*(s+ISD);j++)co.push(div(add(mul(sub(A,mul(F(j),add(one,mul(two,c)))),co[j]),mul(sub(B,mul(F(j-1),c)),co[j-1]||F(0))),mul(F(j+1),add(one,c))));
  const Res=Array.from({length:ISD+1},(_,j)=>co[2*(s+j)]), pref=mul(common,div(mul(two,mul(c,div(powh(add(one,c),k),sq(c)))),pw(c,2*s)));
  const basis=ipmul(Res,Hd),ap=ipmul(basis,a),bp=ipmul(basis,b);
  let out=F(0),uu=half;
  for(let j=0;j<=ISD;j++){
   let mj=div(uu,F(2*j+1)),lj=neg(add(mul(two,LOG2),F(2,2*j+1)));out=add(out,mul(mj,add(ap[j],mul(bp[j],lj))));uu=mul(uu,F(1,4));
  }
  const err=F(1,10000000000n)[1];
  return add(mul(pref,out),[-err,err]);
 });
}
function fastQLow(c,N){
 const ps=[1,2].map(s=>prepare(c,s)),A=innerBoth(c),B=A.map(()=>F(0));
 for(let j=0;j<N;j++)for(let l=0;l<Cct.length;l++){
  let t=F(BigInt(j)*100000000n+BigInt(Cct[l]),100000000n*BigInt(N)),w=F(CW[l][0],CW[l][1]);
  for(let i=0;i<2;i++)B[i]=add(B[i],mul(w,add(ps[i].middle(t),ps[i].outer(t))));
 }
 const e=mul(F(8n*10n**8n),add(pw(F(8,N),17),pw(F(10,N),17)))[1];
 return A.map((v,i)=>add(add(ps[i].exact,v),add(mul(F(2,N),B[i]),[-e,e])));
}

const [lc1,lc2]=fastQLow(F(146,1000),96),
 chk=sub(mul(F(9),lc2),lc1);
if(chk[1]<43928797121387518596589355n||chk[0]>43954841992956299931227775n)throw "first exact overlap";text({overlap:chk.map(String)});

const nd=[0,759612,3015369,6698730,11697778,17860620,25000000,32898993,41317591,50000000,58682409,67101007,75000000,82139380,88302222,93301270,96984631,99240388,100000000].map(j=>F(j,100000000));let L=0n;
for(let j=0;j<2048;j++){let v=I(F(j,2048),F(j+1,2048)),z=0n;
 for(let i=0;i<19;i++){let a=one;for(let k=0;k<19;k++)if(i!==k)a=mul(a,div(sub(v,nd[k]),sub(nd[i],nd[k])));z+=max(a.map(abs));}if(z>L)L=z;}

let W=0n;for(let i=0;i<2048;i++){let t=I(F(i,2048),F(i+1,2048)),v=one;for(const x of nd)v=mul(v,sub(t,x));W=max([W,...v.map(abs)]);}
let den=one;for(let j=0;j<9;j++)den=mul(den,sub(F(4),pw(sub(nd[j],half),2)));
let E=mul(F(4000000000000n,3),div([0n,W],den));
text({lebesgue:String(L),product:String(W),error:E.map(String)});
for(const [j,k] of [[180,220],[220,260],[260,300],[300,350]]){
 const a0=F(j,1000),len=F(k-j,1000);
 const Y=t=>{let c=add(a0,mul(len,t));const [a,b]=fastQLow(c,72);return sub(mul(F(9),b),a);};
 const ym=a=>pt(fl(a[0]+a[1],2n)),a=Y(F(0)),b=Y(F(1)),al=ym(a),bl=ym(b),s=sub(bl,al);
 let d=0n;for(let u=0;u<19;u++){let y=(u===0?a:u===18?b:Y(nd[u])),r=sub(y,add(al,mul(s,nd[u])));d=max([d,...r.map(abs)]);}
 const B=sub([min([al[0],bl[0]]),max([al[1],bl[1]])],mul([0n,L],[0n,d]));const lb=sub(B,E);
 if(lb[0]<=0n)throw "nonpositive guard";
 text({j,k,lower:String(lb[0]),residual:String(d),Q:String(Q),a:a.map(String),b:b.map(String)});
}
