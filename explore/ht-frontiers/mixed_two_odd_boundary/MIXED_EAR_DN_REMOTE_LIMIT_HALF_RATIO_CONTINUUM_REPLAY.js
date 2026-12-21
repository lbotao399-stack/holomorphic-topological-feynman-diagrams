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

const sub=(a,b)=>add(a,mul(Q(-1),b));const V=(q)=>q.map(String).join('/');
const mom=(k,j2)=>ints(k+4,j=>mul(coeff(k,j+1),Q(2,2*(j+1)+j2))).reduce(add,Q(0));
const ex=mom(0,1), ex3=mom(0,3), xc=add(sub(ex,mul(Q(4),mom(1,1))),mul(Q(4),mom(2,1)));
let k=mul(Q(4),ex),j=mul(Q(16,3),ex3),l=mul(Q(8),xc);
console.log('k,j,2kc times sqrt pi',V(k),V(j),V(l));

const z=Q(0),one=Q(1),S0=Q(1,2),J0=14,K0=Number(process.argv[2]||240);
const gt=(x,y)=>sub(x,y)[0]>0n, aq=x=>Q(A(x[0]),x[1]), pw=(x,n)=>{let y=one;for(let i=0;i<n;i++)y=mul(y,x);return y;};
const fac=[1n];for(let j=1;j<=K0*3;j++)fac.push(fac[j-1]*BigInt(j));
const cCache=[],dCache=[];
function cov(j){let a=[];for(let k=0;k<=2*j;k++){
 if(!cCache[k])cCache[k]=ints(k+4,i=>coeff(k,i+1));
 for(let i=0;i<cCache[k].length;i++)a[i]=add(a[i]||z,mul(cCache[k][i],Q(choose(2*j,k)*(-2n)**BigInt(k))));
}return a;}
for(let j=0;j<=J0;j++)dCache[j]=cov(j); console.log('covariance exact through',2*J0);
function aux(j,n){return dCache[j].map((x,i)=>mul(x,Q(2,2*i+n+2))).reduce(add,z)}
const qAm=[one];for(let i=1;i<=2*J0;i++)qAm.push(mul(qAm[i-1],Q(2*i+1,2*i+8)));
function am(j){return qAm.slice(0,2*j+1).map((x,k)=>mul(x,Q(choose(2*j,k)*(-2n)**BigInt(k)))).reduce(add,z)}
const ec=[one,Q(-2)];for(let n=2;n<=K0;n++)ec[n]=mul(Q(2,n),ec[n-2]); // odd powers carry 1/sqrt(pi)
const Gam=[null,[one,1],[one,0]];for(let k=3;k<=2*K0+12;k++)Gam[k]=[mul(Q(k-2,2),Gam[k-2][0]),Gam[k-2][1]];
const calc=ints(K0+1,()=>z);
for(let j=0;j<=J0;j++){let common=Q(2n**BigInt(2*j),fac[2*j]);for(let n=0;n+2*j<=K0;n++){
 let f=n===0?sub(am(j),aux(j,0)):mul(Q(-(n+1)),mul(ec[n],aux(j,n)));
 if(!f[0])continue;
 for(let m=0;2*j+n+2*m<=K0;m++){
  let at=2*j+n+2*m, sigma2=4*j+n+2*m,[Gm,g]=Gam[sigma2];
  if(g!==n%2)throw Error('pi power');
  let t=mul(mul(f,common),mul(Q((-1n)**BigInt(m),fac[m]),Gm));
  calc[at]=add(calc[at],mul(Q(1-sigma2),t));
  if(at+2<=K0)calc[at+2]=add(calc[at+2],mul(Q(sigma2,3),t));
 }
}}
if(calc[0][0]||calc[1][0]||!eq(calc[2],Q(3,50)))throw Error('wrong small expansion');
let bx=ints(K0-1,j=>mul(calc[j+2],pw(S0,j)));
const Bs=ints(K0-1,i=>{let rr=one,b=z;for(let j=0;j<=i;j++){b=add(b,mul(bx[j],rr));if(j<i)rr=mul(rr,Q(i-j,K0-2-j));}return b;});
const mn=Bs.reduce((a,b)=>gt(a,b)?b:a);
function integralBound(s2){
 let [v,p]=Gam[s2];return mul(mul(v,Q(2n**BigInt(s2))),Q(p?2:1)); // Gamma(s2/2)*4^(s2/2), sqrt(pi)<2
}
function Mj(j){
 let p=dCache[j],norm=p.reduce((a,b,i)=>add(a,rat(aq(b),Q(i+1))),z), Am=am(j), val=z;
 let w=[1,3]; // 1/beta +3
 if(j===0){
  for(let i=0;i<2;i++)for(let h=0;h<3;h++)val=add(val,mul(Q(12*w[i]*(h===1?2:1)),integralBound(1+2*i+2*h)));
 }else{
  for(let i=0;i<2;i++){
   val=add(val,mul(mul(Q(w[i]),Am),integralBound(4*j+2*i)));
   for(let h=0;h<3;h++)val=add(val,mul(mul(Q(6*w[i]*(h===1?2:1)),norm),integralBound(4*j+2*i+2*h)));
  }val=mul(rat(val,Q(fac[2*j])),pw(Q(9,4),j));
 }return val;
}
const M=ints(J0+1,Mj).reduce(add,z), rem=mul(mul(Q(12),pw(Q(2,3),K0+1)),M);
// Absolute cosh tail for both active and mixed rays: each coefficient is at most 1, with |Phi|<=1.
const remCos=mul(mul(Q(4),add(am(J0),aux(J0,0))),mul(add(Q(2),Q(1,2*J0+2)),rat(pw(Q(16,25),J0),Q(9,25)))); // after dividing by w^2: 2 rays * 3 per beta integral * 4^-J/(3/4)
const lower=sub(sub(mn,rem),remCos);
console.log('Bernstein min / Cauchy M / remainders / lower',...[mn,M,rem,remCos,lower].map(x=>Number(x[0])/Number(x[1])));
if(!gt(lower,Q(1,25)))throw Error('no uniform normalized positive bound');
