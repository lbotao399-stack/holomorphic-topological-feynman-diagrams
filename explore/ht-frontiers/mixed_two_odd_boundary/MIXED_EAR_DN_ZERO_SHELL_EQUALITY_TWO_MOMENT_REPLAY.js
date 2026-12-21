{
// Standalone exact check of the covariance-weighted Mellin reduction at s=0.
// No imports or floating-point arithmetic in any equality.
const A=x=>x<0n?-x:x, gcd=(x,y)=>y?gcd(y,x%y):A(x);
function Q(x,y=1n){x=BigInt(x);y=BigInt(y);if(!y)throw Error('zero denominator');const g=gcd(x,y)*(y<0n?-1n:1n);return [x/g,y/g]}
const add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),eq=(x,y)=>x[0]===y[0]&&x[1]===y[1],rat=(x,y)=>Q(x[0]*y[1],x[1]*y[0]);
const choose=(n,k)=>{let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a;};
const ints=(n,f)=>Array.from({length:n},(_,j)=>f(j));
const prepP=[];function PfastPlan(k){
 let F=1n;for(let n=2;n<=k+2;n++)F*=BigInt(n);
 let C=Array.from({length:k+2},(_,i)=>Array.from({length:i+1},(_,j)=>choose(i,j))),T=[];
 for(let i=0;i<=k+1;i++)for(let l=0;l<=i;l++)for(let h=0;h<=i-l;h++){
  const K=k+1-i,N=i-l-h,m=k+1-l;
  const H1=ints(K,j=>2+2*j),H2=ints(i-l,j=>2+2*j),I1=ints(K+h,j=>3+2*j),I2=ints(N,j=>1+2*j);
  const dh=Math.ceil(m/2),di=Math.floor(m/2);
  (K>=i-l?H1:H2).splice(0,dh);
  if(K+h>=di)I1.splice(0,di);else I2.splice(1,di);
  T.push([C[k+1][i]*C[i][l]*C[i-l][h]*(F/BigInt(k+2+l-i+h))*2n**BigInt(l),
     [...H1,...H2,...I1,...I2].map(BigInt),ints(l,j=>BigInt(1+2*j))]);
 }
 return [T,F*2n**BigInt(2*k+2)]
}
function P(k,s){
 if(!prepP[k])prepP[k]=PfastPlan(k);
 let [T,F]=prepP[k],sum=0n,S=2n*BigInt(s);
 for(let [w,H,I] of T){for(let n of H){w*=n-S;if(!w)break;}if(w)for(let n of I)w*=n+S;sum+=w;}
 return Q(sum,F);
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

const sub=(a,b)=>add(a,mul(Q(-1),b));const V=(q)=>q.map(String).join('/');
const mom=(k,j2)=>ints(k+4,j=>mul(coeff(k,j+1),Q(2,2*(j+1)+j2))).reduce(add,Q(0));
const ex=mom(0,1), ex3=mom(0,3), xc=add(sub(ex,mul(Q(4),mom(1,1))),mul(Q(4),mom(2,1)));
let k=mul(Q(4),ex),j=mul(Q(16,3),ex3),l=mul(Q(8),xc);


const z=Q(0),one=Q(1),S0=Q(1,4),J0=22,K0=120;
const gt=(x,y)=>sub(x,y)[0]>0n, aq=x=>Q(A(x[0]),x[1]), pw=(x,n)=>{let y=one;for(let i=0;i<n;i++)y=mul(y,x);return y;};
const fac=[1n];for(let j=1;j<=K0*3;j++)fac.push(fac[j-1]*BigInt(j));
const cCache=[],dCache=[];
function cov(j){let a=[];for(let k=0;k<=2*j;k++){
 if(!cCache[k]){cCache[k]=ints(k+4,i=>coeff(k,i+1));prepP[k]=null;}
 for(let i=0;i<cCache[k].length;i++)a[i]=add(a[i]||z,mul(cCache[k][i],Q(choose(2*j,k)*(-2n)**BigInt(k))));
}return a;}



const mv=[Q(17,100),Q(181,2800),Q(439,13440),Q(2029,105600),Q(4553,366080),Q(80141,9318400)];
const av=[Q(3,10),Q(13,80),Q(17,160),Q(49,640),Q(15,256),Q(957,20480)];
for(let n=1;n<=6;n++){
 const x=cov(n).map((q,j)=>mul(q,Q(1,j+1))).reduce(add,z);
 const a=ints(2*n+1,j=>mul(Q(choose(2*n,j)*(-2n)**BigInt(j)),rat(B(3+2*j,7)[0],B(3,7)[0]))).reduce(add,z);
 if(!eq(x,mv[n-1])||!eq(a,av[n-1])||!gt(a,x))throw Error('strict low moment');
}
let [bb,p]=B(5,28),[cc,pp]=B(6,28);
if(p!==0||pp!==0)throw Error('nonrational beta guard');
const K14=14,L=mul(Q(128*7,15*22),sub(one,Q(25,4*(2*K14+5)))), U=add(mul(Q(99*56,70*25),rat(cc,bb)),mul(Q(28,5),Q(5,2*K14+5)));
if(!gt(L,U)||!eq(L,Q(11984,5445))||!eq(U,Q(112433859271n,55364812800n)))throw Error('strict all-higher guard');
const dp=cov(1),d0=cov(0),ex14=q=>q.map((v,i)=>mul(v,Q(4,4*(i+1)+1))).reduce(add,z);
if(!eq(sub(ex14(dp),mul(ex14(d0),mv[0])),Q(-57088,8701875)))throw Error('phase-pin correlation');
const [s42,pi42]=B(5,3),[s06,pi06]=B(1,7);
if(pi42!==2||pi06!==2||!eq(add(mul(Q(1,2),s42),mul(Q(1,8),s06)),Q(9,128))||!eq(mul(Q(1,4),mul(Q(1,8),add(Q(8),Q(8,5)))),Q(3,10)))throw Error('active moment constants');

}
{
// Exact rational identities for the physical angular source polynomial and native pin moments.
// No libraries, logs, pi or floating-point arithmetic enter the assertions.
const ab=x=>x<0n?-x:x, gcd=(a,b)=>b?gcd(b,a%b):ab(a);
function Q(a,b=1n){a=BigInt(a);b=BigInt(b);let g=gcd(a,b)*(b<0n?-1n:1n);return [a/g,b/g]}
const ze=Q(0),on=Q(1),A=(a,b)=>Q(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),M=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),N=a=>Q(-a[0],a[1]),S=(a,b)=>A(a,N(b));
function B(n,k){let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n+1-j)/BigInt(j);return a}
const P=(xs)=>xs.map(a=>Array.isArray(a)?Q(...a):Q(a));
const sum=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>A(a[i]||ze,b[i]||ze));
const scale=(a,b)=>a.map(x=>M(x,b));
const mul=(a,b)=>{let v=Array.from({length:a.length+b.length-1},()=>ze);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)v[i+j]=A(v[i+j],M(a[i],b[j]));return v};
const pw=(a,k)=>{let v=[on];for(let j=0;j<k;j++)v=mul(v,a);return v};
const mon=(n,c)=>Array.from({length:n+1},(_,i)=>i===n?c:ze);
const eq=(a,b,label)=>{if(sum(a,scale(b,Q(-1))).some(x=>x[0]))throw Error(label)};
const R=(a,k)=>Array.from({length:a.length},(_,j)=>a.slice(j).reduce((v,x,i)=>A(v,M(x,Q(B(j+i,j)*BigInt(k)**BigInt(i)))),ze));
const onePlus=P([1,1]),oneMinusSquare=P([1,0,-1]);
const arcs=[P([1]),P([[1,2]]),P([[3,8],[1,8]]),P([[5,16],[1,4],[1,16]]),P([[35,128],[47,128],[25,128],[5,128]])];
for(let j=0;j<4;j++){
 const a=Q(B(2*j,j),4n**BigInt(j)),b=Q(B(2*j+2,j+1),4n**BigInt(j+1));
 eq(mul(oneMinusSquare,arcs[j+1]),sum(mul(onePlus,arcs[j]),scale(pw(onePlus,j+2),S(b,a))),'angular recurrence');
}

function der(a){return a.slice(1).map((c,i)=>M(c,Q(i+1)))}
let y=P([0,1]),yy=P([0,0,1]), y1=P([1,1]), y12=pw(y1,2);
const ans=[P([2,-2]),P([[3,2],-3]),P([[3,64],[-1,8]])];
const tD=[scale(mul(oneMinusSquare,arcs[0]),Q(2)),scale(mul(oneMinusSquare,arcs[1]),Q(3)),scale(mul(oneMinusSquare,arcs[2]),Q(1,8))];
// tD degree 0,2,4 denominators (1+y)^(1,2,3).
const dP=[[ze],scale(yy,Q(3)),scale(mul(yy,P([3,2])),Q(1,16))];
const dPden=[0,1,2];
for(let i=0;i<3;i++)eq(sum(mul(tD[i],pw(y1,2-i)),scale(mul(dP[i],pw(y1,3-dPden[i])),Q(-1))),mul(ans[i],pw(y1,3)),'equal-ear rational identity');
const pth=P([2,[3,2],[3,64]]),qth=P([2,3,[1,8]]);
eq(sum(mul(der(pth),qth),scale(mul(pth,der(qth)),Q(-1))),P([-3,[-5,16],[-3,64]]),'source derivative sign');
const ev=(p,x)=>p.reduceRight((v,c)=>A(c,M(x,v)),ze);
eq([M(ev(pth,Q(4)),Q(ev(qth,Q(4))[1],ev(qth,Q(4))[0]))],P([[35,64]]),'source endpoint');
if(!(3n*35n*35n<64n*64n))throw Error('Jensen endpoint');
console.log('Exact angular equality, active/mixed moments, tail, phase-pin covariance and source orientation pass.');

}
