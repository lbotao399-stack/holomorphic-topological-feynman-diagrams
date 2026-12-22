// Exact correlated shape masses and outward-padded directed fixed-b/L derivative quadrature.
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
 if(!cCache[k]){cCache[k]=ints(Math.min(hi+2,k+4),i=>coeff(k,i+1));prepP[k]=null;}
 for(let i=0;i<cCache[k].length;i++)a[i]=add(a[i]||z,mul(cCache[k][i],Q(choose(2*j,k)*(-2n)**BigInt(k))));
}return a;}



const pa=(a,b)=>ints(Math.max(a.length,b.length),k=>add(a[k]||z,b[k]||z));
const pm=(a,b)=>{const r=ints(a.length+b.length-1,()=>z);for(let j=0;j<a.length;j++)for(let k=0;k<b.length;k++)r[j+k]=add(r[j+k],mul(a[j],b[k]));return r;};
const ps=(a,c)=>a.map(v=>mul(v,c)), pd=a=>a.slice(1).map((q,j)=>mul(q,Q(j+1))), xpoly=a=>[z,...a];
const bern=a=>ints(a.length,k=>ints(k+1,j=>mul(a[j],Q(choose(k,j),choose(a.length-1,j)))).reduce(add,z));
const pwr=(a,n)=>{let z0=[one]; for(let j=0;j<n;j++)z0=pm(z0,a);return z0;};
const ratPoly=a=>a.map(x=>Q(x));
const spec=[
 [[26,53,-39],50,[65,1508,-508,-1248,663],250,[3,10],[17,100],[13,100],[17,60]],
 [[166,531,-657,170],700,[3154,188244,-87201,-382826,482499,-211140,32470],70000,[13,80],[181,2800],[137,1400],[181,910]],
 [[466,2069,-3387,1601,-245],3360,[6757,993512,-426522,-3795132,6803666,-5222600,2118314,-445900,38465],627200,[17,160],[439,13440],[989,13440],[439,2856]],
 [[974,5591,-11061,7288,-2093,225],10560,[22402,10848412,-3218435,-67282838,148884346,-155377214,95923438,-37045838,8836648,-1195650,70425],10137600,[49,640],[2029,105600],[757,13200],[2029,16170]]
];

function divAtOne(a,n){
 let p=a.slice();for(let k=0;k<n;k++){let q=p.slice(0,-1);for(let j=1;j<q.length;j++)q[j]=add(q[j],q[j-1]);if(!eq(p.at(-1),mul(Q(-1),q.at(-1))))throw Error("nonzero remainder");p=q;}
 return p;
}
function toInt(a){const l=a.reduce((s,x)=>s/gcd(s,x[1])*x[1],1n);return [a.map(x=>String(x[0]*(l/x[1]))),String(l)]}
function minB(x){return x.reduce((u,v)=>gt(u,v)?v:u)}

function composeLin(a,l,r){
 return ints(a.length,k=>a.slice(k).map((v,z)=>mul(v,mul(Q(choose(z+k,k)),mul(pw(l,z),pw(r,k))))).reduce(add,z));
}
const [lo,hi]=process.argv.slice(2).map(Number); if (!(lo===20 && hi===20)) throw Error("select a verified subset of j=1..18"); for(let n=lo;n<=hi;n++){
 const f=cov(n);
 const d=n+1,N=2*d+1;
 function getsigns(l,h){
 const b=ints(d+1,k=>ints(k+1,i=>i>=l&&i<=h?mul(f[i],Q(choose(N-i,k-i),choose(d,k))):z).reduce(add,z));
 const positive=b.every(x=>x[0]>0n);
 let m=b.slice(1,-1).map((x,i)=>sub(mul(x,x),mul(b[i],b[i+2]))).reverse(), sig=[];
 while (m.length){sig.push(m[0][0]>0n?'p':m[0][0]<0n?'n':'z');m=m.slice(1).map((x,i)=>sub(x,m[i]))}
 return [positive,sig.join('')];
 }
 const b=ints(d+1,k=>ints(k+1,i=>mul(f[i],Q(choose(N-i,k-i),choose(d,k)))).reduce(add,z));let m=b.slice(1,-1).map((x,i)=>sub(mul(x,x),mul(b[i],b[i+2]))).reverse();
 if(b.some(x=>x[0]<=0n)||m.some(x=>x[0]<=0n))throw Error("raw Bernstein signs fail");
 let t=m.slice(1), mm=[], tt=[];
 while(t.length){tt.push(t[0]);t=t.slice(1).map((x,i)=>sub(x,t[i]));}
 while(m.length){mm.push(m[0]);m=m.slice(1).map((x,i)=>sub(x,m[i]));}
 const v=Q(-32040850701754195445884457n,1642358803592497800884932201938944000n);
 if(!eq(tt[18],v)||!eq(add(mm[18],mm[19]),v))throw Error("terminal contradiction changed");
 console.log({mode:n,positiveNativeBernstein:true,positiveAdjacentMinors:true,shiftedOrder18:V(v),M18:V(mm[18]),M19:V(mm[19])});
}
