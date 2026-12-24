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

const PD=86, TD=108, AC=F(3,16), alpha0=F(2,3);
const vz=()=>Array.from({length:PD+1},()=>F(0));
const vc=d=>{let x=vz();x[0]=d;return x;};
const va=(p,q)=>p.map((v,i)=>add(v,q[i]));
const vs=(p,a)=>p.map(v=>mul(v,a));
const vm=(p,q)=>p.map((_,i)=>{let v=F(0);for(let j=0;j<=i;j++)v=add(v,mul(p[j],q[i-j]));return v;});
function cfp(c,N=80){
 const ec=div(sub(one,c),add(one,c)), ph=div(pw(AC,2),ec), ca=mul(two,AC),cb=add(pw(AC,2),ph);
 const Qpow=(p)=>{let v=[one];for(let j=0;j<PD;j++){
  let a=mul(F(p-j),mul(ca,v[j])),b=mul(F(2*p-j+1),mul(cb,v[j-1]||F(0)));
  v.push(div(add(a,b),F(j+1)));}return v;};
 function HalfPow(){let v=[one];for(let j=0;j<PD;j++){
  let a=mul(F(-2*j-1,2),mul(ca,v[j])),b=mul(F(-j),mul(cb,v[j-1]||F(0)));
  v.push(div(add(a,b),F(j+1)));}return v;}
 const inv=Qpow(-1), lnE=neg(logNeg(ec)), lnA=neg(logNeg(AC)), K=vc(sub(lnE,mul(two,lnA)));
 for(let j=1;j<=PD;j++)K[j]=div(add(mul(ca,inv[j-1]),mul(mul(two,cb),inv[j-2]||F(0))),F(j));
 const w=inv.map((_,j)=>j>=2?mul(ph,inv[j-2]):F(0));
 let S=vz(),Sd=vz(),T=vz(),Td=vz(),q=one,d=sub(mul(F(4),LOG2),F(4)),hp=one;
 for(let l=1;2*l<=PD;l++){
  let v=Qpow(-l),ql=div(q,F(l)),ss=neg(mul(ql,add(d,F(1,l)))),tt=mul(q,d);hp=mul(hp,ph);
  for(let j=2*l;j<=PD;j++){let m=mul(hp,v[j-2*l]);S[j]=add(S[j],mul(ql,m));Sd[j]=add(Sd[j],mul(ss,m));T[j]=add(T[j],mul(q,m));Td[j]=add(Td[j],mul(tt,m));}
  q=mul(q,F((2*l+1)**2,4*l*l));d=add(d,F(2,l*(2*l+1)));
 }
 const H=va(vc(F(4)),va(Sd,vs(vm(S,K),neg(one)))),HL=vs(S,two),G=va(Td,vm(T,K)),GL=vs(T,neg(two));
 const H2=(a,b)=>vs(va(vm(va(vc(two),w),a),vs(vm(va(vc(one),vs(w,neg(one))),b),two)),F(1,3));
 const hp0=HalfPow(), prefPoly=hp0.map((_,j)=>add(hp0[j],add(mul(ca,hp0[j-1]||F(0)),mul(pw(AC,2),hp0[j-2]||F(0)))));
 const lam=div(c,AC),bn=[one];for(let n=0;n<TD;n++)bn.push(mul(bn[n],mul(lam,F(-2*n-1,2*(n+1)))));
 const tau=(j,s,log)=>{let a=F(0);for(let n=0;n<=TD;n++) {
   let den=F(2*(n-j+2*s)-1,2);a=add(a,div(bn[n],log?pw(den,2):den));}return j%2?a:neg(a);};
 const C=div(sq(AC),mul(F(8),mul(powh(add(one,c),2),sq(ec))));
 const out=[];
 for(let s=1;s<=2;s++){
  let A=vm(prefPoly,s===1?H:H2(H,G)), B=vm(prefPoly,s===1?HL:H2(HL,GL)), ir=F(0);
  for(let j=0;j<=PD;j++){
    ir=add(ir,mul(A[j],tau(j,s,false)));if(j>=2*s)ir=add(ir,mul(B[j],tau(j-2*s,0,true)));}
  let loc=mul(div(C,pw(AC,2*s)),ir), ex=F(0);
  for(let j=0;j<N;j++)for(let l=0;l<Cct.length;l++){
   let u=F(BigInt(j)*100000000n+BigInt(Cct[l]),100000000n*BigInt(N)),x=add(neg(one),mul(sub(one,AC),u)),v=add(one,x);
   let Le=mul(ec,pw(v,2)),D=add(pw(x,2),Le),z=div(Le,D);
   let q=div(mul(pw(v,2),hyper(z,s)),mul(mul(sq(sub(c,x)),pw(x,2*s)),sq(D)));
   ex=add(ex,mul(F(CW[l][0],CW[l][1]),q));}
  ex=mul(ex,div(mul(div(PI,F(8)),sub(one,AC)),mul(F(N),powh(add(one,c),2))));
  const E=mul(F(8n*10n**6n),pw(F(25,2*N),17))[1]+F(1,100000000000n)[1];
  out.push(add(add(loc,ex),[-E,E]));
 }
 return out;
}

let F0=(()=>{let [a,b]=cfp(F(0));return sub(mul(F(9),b),a)})();
const old0=mul(mul(F(2),mul(sq(F(2)),PI)),[-570442861538595707552617745n,-375034122519510596790173826n]);
if(F0[1]<old0[0]||F0[0]>old0[1])throw "open endpoint normalization";
let F125=(()=>{let [a,b]=cfp(F(125,1000));return sub(mul(F(9),b),a)})();
const old125=mul(div(PI,F(8)),[-1285302397227333279090030641n,-1285188264415602579111395805n]);
if(F125[1]<old125[0]||F125[0]>old125[1])throw "interior normalization";
text({cross:[F0,F125].map(a=>a.map(String))});

const nd=[0,759612,3015369,6698730,11697778,17860620,25000000,32898993,41317591,50000000,58682409,67101007,75000000,82139380,88302222,93301270,96984631,99240388,100000000].map(j=>F(j,100000000));let L=0n;
for(let j=0;j<2048;j++){let v=I(F(j,2048),F(j+1,2048)),z=0n;
 for(let i=0;i<19;i++){let a=one;for(let k=0;k<19;k++)if(i!==k)a=mul(a,div(sub(v,nd[k]),sub(nd[i],nd[k])));z+=max(a.map(abs));}if(z>L)L=z;}

let W=0n;for(let i=0;i<2048;i++){let t=I(F(i,2048),F(i+1,2048)),v=one;for(const x of nd)v=mul(v,sub(t,x));W=max([W,...v.map(abs)]);}
let den=one;for(let j=0;j<9;j++)den=mul(den,sub(F(4),pw(sub(nd[j],half),2)));
let E=mul(F(20000000,3),div([0n,W],den));
text({lebesgue:String(L),product:String(W),error:E.map(String)});
for(const [j,k] of [[0,35],[35,70],[70,100],[100,125]]){
 const a0=F(j,1000),len=F(k-j,1000);
 const Y=t=>{let c=add(a0,mul(len,t));const [a,b]=cfp(c);return sub(a,mul(F(9),b));};
 const ym=a=>pt(fl(a[0]+a[1],2n)),a=Y(F(0)),b=Y(F(1)),al=ym(a),bl=ym(b),s=sub(bl,al);
 let d=0n;for(let u=0;u<19;u++){let y=(u===0?a:u===18?b:Y(nd[u])),r=sub(y,add(al,mul(s,nd[u])));d=max([d,...r.map(abs)]);}
 const B=sub([min([al[0],bl[0]]),max([al[1],bl[1]])],mul([0n,L],[0n,d]));const lb=sub(B,E);
 if(lb[0]<=0n)throw "not strictly negative";
 text({j,k,lower:String(lb[0]),residual:String(d),Q:String(Q),a:a.map(String),b:b.map(String)});
}
