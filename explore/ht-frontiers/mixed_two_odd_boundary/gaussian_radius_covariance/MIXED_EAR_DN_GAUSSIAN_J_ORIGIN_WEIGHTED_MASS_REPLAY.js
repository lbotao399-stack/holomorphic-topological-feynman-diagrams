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



function expPair(x){
 let S=Q(1),term=Q(1),lo,hi;
 for(let j=1;j<=24;j++){term=rat(mul(term,x),Q(j));S=j%2?sub(S,term):add(S,term);if(j===23)lo=S;if(j===24)hi=S;}
 return [lo,hi];
}
function Gammalo(n,a,b){
 let Sa=Q(1),Sb=Q(1),ta=Q(1),tb=Q(1);
 for(let j=1;j<=n;j++){ta=rat(mul(ta,mul(Q(2),a)),Q(j));tb=rat(mul(tb,mul(Q(2),b)),Q(j));Sa=add(Sa,ta);Sb=add(Sb,tb);}
 let d=mul(Q(1,2),sub(mul(expPair(mul(Q(2),a))[0],Sa),mul(expPair(mul(Q(2),b))[1],Sb)));
 return gt(d,z)?d:z;
}
let cs=[],xs=[];
for(let n=0;n<=6;n++){
 let cc=cov(n);
 let cM=cc.reduce((S,x,j)=>add(S,rat(x,Q(j+1))),z);
 let cX=cc.reduce((S,x,j)=>add(S,mul(x,Q(2,2*j+3))),z);
 let cA=ints(2*n+1,j=>{let [v]=B(3+2*j,7),[q]=B(3,7);return mul(Q(choose(2*n,j)*(-2n)**BigInt(j)),rat(v,q));}).reduce(add,z);
 cs.push(sub(cA,cM));xs.push(cX);if(gt(z,cs[n])||gt(z,xs[n]))throw Error("signed coefficient");
}
let rootLo=[0,3535,5000,6123,7071,7905,8660,9354,10000], EE=[20,23,26,29,29,29,30,31], total=z, Btotal=z;
for(let i=0;i<8;i++){
 let a=Q(i,8),b=Q(i+1,8),q0=Q(rootLo[i],10000),q1=Q(rootLo[i+1],10000);
 if(gt(pw(q0,2),a)||gt(pw(q1,2),b))throw Error("sqrt lower");
 let beta=rat(sub(q1,q0),sub(b,a)), alpha=sub(q0,mul(beta,a));if(gt(z,alpha)||gt(z,beta))throw Error("coeff negative");
 let M=z;for(let n=0;n<=6;n++){
  let t=Q(rootLo[i+1]+1,10000);if(gt(b,pw(t,2)))throw Error("sqrt upper");let X=mul(rat(add(Q(2),t),pw(add(Q(1),t),2)),xs[n]), A=add(cs[n],mul(X,alpha)), C=mul(mul(X,beta),Q(2*n+1,2));
  M=add(M,add(mul(A,Gammalo(2*n,a,b)),mul(C,Gammalo(2*n+1,a,b))));
 }
 total=add(total,mul(Q(EE[i],100),M));Btotal=add(Btotal,M);
}
if(!gt(total,Q(36,1000))||!gt(Btotal,Q(135,1000))) throw Error("weighted origin lower");
console.log("weighted origin guards PASS");
