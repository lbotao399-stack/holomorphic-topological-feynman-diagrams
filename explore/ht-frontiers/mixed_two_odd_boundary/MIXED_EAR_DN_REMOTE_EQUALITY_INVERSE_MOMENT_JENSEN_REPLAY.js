// Standalone exact check of the covariance-weighted Mellin reduction at s=0.
// No imports or floating-point arithmetic in any equality.
const A=x=>x<0n?-x:x, gcd=(x,y)=>y?gcd(y,x%y):A(x);
function Q(x,y=1n){x=BigInt(x);y=BigInt(y);if(!y)throw Error('zero denominator');const g=gcd(x,y)*(y<0n?-1n:1n);return [x/g,y/g]}
const add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),eq=(x,y)=>x[0]===y[0]&&x[1]===y[1],rat=(x,y)=>Q(x[0]*y[1],x[1]*y[0]);
const choose=(n,k)=>{let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a;};
const ints=(n,f)=>Array.from({length:n},(_,j)=>f(j));
function P(k,s) {let q=Q(0);
 for(let i=0;i<=k+1;i++)for(let l=0;l<=i;l++)for(let h=0;h<=i-l;h++){
  const K=k+1-i,N=i-l-h,m=k+1-l;
  const H1=ints(K,j=>Q(1-s+j)),H2=ints(i-l,j=>Q(1-s+j)),I1=ints(K+h,j=>Q(3-2*s+2*j,2)),I2=ints(N,j=>Q(1-2*s+2*j,2));
  const dh=Math.ceil(m/2),di=Math.floor(m/2);
  (K>=i-l?H1:H2).splice(0,dh);
  if(K+h>=di)I1.splice(0,di);else I2.splice(1,di);
  const z=[...H1,...H2,...I1,...I2,...ints(l,j=>Q(1+2*s+2*j,2))].reduce(mul,Q(1));
  q=add(q,mul(z,Q(choose(k+1,i)*choose(i,l)*choose(i-l,h),BigInt(k+2+l-i+h)*2n**BigInt(m))));
 }
 return q;
}
function coeff(k,j){let d=1n;for(let l=1;l<=k+4;l++)if(l!==j)d*=BigInt(l-j);return mul(Q(96,5n*d),P(k,j))}
function G(t){if(t===1||t===2)return [Q(1),t===1?1:0];if(t<1)throw Error('pole');let [v,p]=G(t-2);return [mul(Q(t-2,2),v),p]}
function B(a,b){let [x,i]=G(a),[y,j]=G(b),[z,k]=G(a+b);return [rat(mul(x,y),z),i+j-k]}
function native(k){let S=Q(0),deg=null;
 for(let i=0;i<=k+1;i++)for(let l=0;l<=i;l++)for(let h=0;h<=i-l;h++){
  let x=Q(choose(k+1,i)*choose(i,l)*choose(i-l,h),k+2+l-i+h),p=0;
  for(let [u,v] of [[3,7+2*k],[3+2*i,4+2*k-2*i],[1+2*l,2+2*i-2*l],[5+2*k-2*i+2*h,1+2*i-2*l-2*h]]){const [w,e]=B(u,v);x=mul(x,w);p+=e}
  if(deg===null)deg=p;if(deg!==p)throw Error('inconsistent pi power');S=add(S,x);
 }
 if(deg!==4)throw Error('wrong pi power');return S;
}


const sub=(a,b)=>add(a,mul(Q(-1),b)), neg=a=>mul(Q(-1),a), zero=Q(0), one=Q(1);
const good=x=>x[0]>0n, v=x=>x.map(String).join('/'), dec=x=>Number(x[0])/Number(x[1]);
const pAdd=(p,q)=>ints(Math.max(p.length,q.length),i=>add(p[i]||zero,q[i]||zero));
const pM=(p,c)=>p.map(a=>mul(a,c)), pSh=(p,n)=>[...ints(n,()=>zero),...p];
const pMul=(p,q)=>q.reduce((a,c,i)=>pAdd(a,pSh(pM(p,c),i)),[]);
const sh=(p)=>ints(p.length,i=>{let s=zero;for(let j=i;j<p.length;j++)s=add(s,mul(p[j],Q(choose(j,i)*(-1n)**BigInt(j-i))));return s});
const a2=(x,y)=>[add(x[0],y[0]),add(x[1],y[1])],m2=(x,y)=>[add(mul(x[0],y[0]),mul(Q(2),mul(x[1],y[1]))),add(mul(x[0],y[1]),mul(x[1],y[0]))],sm2=(x,q)=>[mul(x[0],q),mul(x[1],q)];
let ppos=[[one,zero]],pneg=[[one,zero]];
for(let i=1;i<=200;i++) {ppos.push(m2(ppos[i-1],[one,Q(1,2)]));pneg.push(m2(pneg[i-1],[Q(2),Q(-1)]));}
const eP=e=>e>=0?ppos[e]:pneg[-e];
const dif=e=>a2(eP(e),[Q(-1),zero]);
const a3=(x,y)=>[add(x[0],y[0]),add(x[1],y[1]),add(x[2],y[2])],sm3=(x,q)=>x.map(t=>mul(t,q));
function integ(p,m){
 let q=sh(p),s=[zero,zero,zero];for(let j=0;j<q.length;j++){let e=j-m+1;if(e===0)s[2]=add(s[2],q[j]);else {let f=sm2(dif(e),rat(q[j],Q(e)));s=a3(s,[...f,zero]);}}return s;
}
function logInt(p){
 let q=sh(p), s=[zero,zero,zero],z=[zero,zero];for(let j=0;j<q.length;j++){let e=j+1,f=sm2(dif(e),rat(q[j],Q(-e*e)));s=a3(s,[...f,zero]);z=a2(z,sm2(eP(e),rat(q[j],Q(e))));}return [s,z];
}
function subst(p){let z=ints(2*p.length,()=>zero);for(let j=0;j<p.length;j++)z[2*j+1]=mul(p[j],Q(4n*2n**BigInt(j)));return z;}
const R=[[],[one]];for(let k=1;k<80;k++){
 let q=R[k],der=q.slice(1).map((a,j)=>mul(a,Q(j+1)));
 R.push(pAdd(pAdd(q,pSh(pM(q,Q(1,2)),1)),pSh(pM(pAdd(der,pSh(der,1)),Q(1,2*k)),1)));
}
const pCache=[];
function shape(n){
 let d=[];for(let j=0;j<=2*n;j++){
   if(!pCache[j])pCache[j]=ints(j+4,k=>coeff(j,k+1));
   d=pAdd(d,pM(pCache[j],Q(choose(2*n,j)*(-2n)**BigInt(j))));
 }return d;
}
const N=6; // fixed minimal order for the combined lower and inverse-moment upper certificate
const ISO=10n**100n;
function isqrt(n){let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
const rr=isqrt(2n*ISO*ISO);let SB=[Q(rr,ISO),Q(rr+1n,ISO)];
const floor=(x,y)=>x>=0n?x/y:-((-x+y-1n)/y),ceil=(x,y)=>-floor(-x,y);
function logAtanhBounds(lower,upper){
 let l=floor(lower[0]*ISO,lower[1]),h=ceil(upper[0]*ISO,upper[1]);
 let L=l,H=h,ls=l,hs=h;
 for(let j=1;j<=122;j++){
  L=floor(L*l*l,ISO*ISO); H=ceil(H*h*h,ISO*ISO);
  ls+=floor(L,BigInt(2*j+1));hs+=ceil(H,BigInt(2*j+1));
 }
 return [Q(2n*ls,ISO),Q(2n*hs+1n,ISO)];
}
const LB=logAtanhBounds(rat(sub(mul(Q(2),SB[0]),one),Q(7)),rat(sub(mul(Q(2),SB[1]),one),Q(7))), L2=logAtanhBounds(Q(1,3),Q(1,3));
function ba(x,B){return good(x)?B.map(b=>mul(x,b)):B.slice().reverse().map(b=>mul(x,b));}
function be(x,y){let u=ba(x[1],SB),v=ba(add(x[2],y),LB);return [sub(add(add(add(x[0],u[0]),v[0]),L2[0]),Q(41,20)),sub(add(add(add(x[0],u[1]),v[1]),L2[1]),Q(41,20))];}
let cov=shape(0), q=subst(cov), v0=logInt(q), S=a3(a3(a3([Q(2),zero,zero],sm3(v0[0],Q(2))),sm3(integ(pMul(q,R[1]),1),Q(-8,3))),sm3(integ(pMul(q,R[2]),2),Q(4,3))), sl=sm2(v0[1],Q(2));
const priorNative=native(0);
let em=one, y=one, v12=zero, tailRay=Q(8);
for(let n=1;n<=12;n++){
 v12=rat(native(n),priorNative); em=add(em,v12); y=mul(y,Q(5+2*n,8+2*n));
}
for(let i=0;i<=12;i++)tailRay=mul(tailRay,Q(7+2*i,8+2*i));
const ray=mul(Q(1,4),add(Q(16,5),add(em,mul(rat(v12,y),tailRay))));
if(!eq(ray,Q(55241274313n,39360921600n)))throw Error('inverse-ray moment bound mismatch');
let mom=one;
for(let n=1;n<=N;n++){
 let c=shape(n), d=subst(c), a=2*n;
 let z=a3(a3(sm3(integ(pMul(d,R[a]),a),sub(Q(2),Q(1,2*n))),sm3(integ(pMul(d,R[a+1]),a+1),Q(-4*(a+2),3))),sm3(integ(pMul(d,R[a+2]),a+2),Q(4*(a+1),3)));
 S=a3(S,z);mom=add(mom,c.map((x,j)=>mul(x,Q(1,j+1))).reduce(add,zero));
 let b=be(S,add(sl[0],mul(sl[1],SB[0])));if(!eq(sl[1],zero))throw Error('sqrt coefficient in base log unexpectedly not zero');
 let t=mul(add(Q(2,3),Q(1,2*n+2)),sub(ray,mom));
 console.log(n,dec(b[0]),dec(t),dec(sub(b[0],t)),String(b[0][0]).length);
 if(n===N && !good(sub(sub(b[0],t),Q(1,20))))throw Error('margin not certified');if(n===6&&(!good(sub(Q(6311,50000),b[1]))||!good(sub(Q(959,10000),sub(ray,mom)))))throw Error('source monotonicity upper margins');
}

const Gupper=add(Q(6311,50000),mul(Q(2),Q(959,10000)));
const g2lower=sub(Q(6,5),mul(Q(1,2),ray));
if(!good(sub(mul(Q(2,3),g2lower),Gupper)))throw Error('g1<2g2 margin');
console.log('Exact source/Jensen guard: Gupper =',v(Gupper),'; g2lower =',v(g2lower),'; Gupper < (2/3) g2lower');
