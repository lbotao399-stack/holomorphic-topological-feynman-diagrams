// Exact projective cusp cone checks; all constants below are rational.
// No imports or floating-point arithmetic in any equality.
const A=x=>x<0n?-x:x, gcd=(x,y)=>y?gcd(y,x%y):A(x);
function Q(x,y=1n){x=BigInt(x);y=BigInt(y);if(!y)throw Error('zero denominator');const g=gcd(x,y)*(y<0n?-1n:1n);return [x/g,y/g]}
const add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),eq=(x,y)=>x[0]===y[0]&&x[1]===y[1],rat=(x,y)=>Q(x[0]*y[1],x[1]*y[0]);
const choose=(n,k)=>{let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a;};
const ints=(n,f)=>Array.from({length:n},(_,j)=>f(j));
function G(t){if(t===1||t===2)return [Q(1),t===1?1:0];if(t<1)throw Error('pole');let [v,p]=G(t-2);return [mul(Q(t-2,2),v),p]}
function B(a,b){let [x,i]=G(a),[y,j]=G(b),[z,k]=G(a+b);return [rat(mul(x,y),z),i+j-k]}

const neg=x=>mul(Q(-1),x),sub=(x,y)=>add(x,neg(y)),gt=(x,y)=>sub(x,y)[0]>0n;
function bp(a,b){let [x,p]=B(a,b);if(p!==2)throw Error('expected one pi factor');return x;}
function tm(m,n){let a=Q(0);for(let l=0;l<=n;l++)a=add(a,mul(Q((-1n)**BigInt(l)*choose(n,l),2*(m+l+1)),bp(2*(m+l+1)+1,1)));return a;}
const B0=bp(1,11);
const Ev=rat(sub(tm(0,3),bp(3,9)),B0);
const Ev3=rat(add(sub(mul(Q(2),bp(3,7)),mul(Q(3),tm(1,2))),bp(5,7)),B0);
const B1=mul(Q(1,4),sub(Ev,mul(Q(3),Ev3)));
if(!eq(Ev,Q(65,252))||!eq(Ev3,Q(19,252))||!eq(B1,Q(1,126)))throw Error('shell zero moments');

const zero=Q(0), one=Q(1), P0=[zero,zero];
function pa(x,y){return [add(x[0],y[0]),add(x[1],y[1])];}
function pm(x,y){return [mul(x[0],y),mul(x[1],y)];}
function gp(t){if(t>0)return G(t);if(t%2===0)throw Error('gamma pole');let [x,v]=gp(t+2);return [mul(Q(2,t),x),v];}
function bf(a,b){
 if((a+b)%2===0&&a+b<=0)return zero;
 let [x,i]=gp(a),[y,j]=gp(b),[z,k]=gp(a+b);
 return rat(mul(x,y),z);
}
function bd(a,b){
 let t=a+b;if(t%2!==0||b%2===0||b<=0)throw Error('psi domain');
 if(t<=0){let f=1n,N=-t/2;for(let j=1;j<=N;j++)f*=BigInt(j);let [x,j]=gp(a),[y,k]=gp(b);if(j+k!==2)throw Error('pi power');return [mul(mul(x,y),Q((-1n)**BigInt(N)*f)),zero];}
 let c=zero;for(let j=1;j<b;j+=2)c=add(c,Q(2,j));for(let j=1;j<t/2;j++)c=add(c,Q(-1,j));
 let x=bf(a,b);return [mul(x,c),mul(Q(-2),x)];
}
function IK(j,e,h,N){
 let a=2*j-2*N-1,b=2*e-2*h+1,out=P0;
 for(let l=0;l<=N;l++){let z=l-e+1,f=z===0?pm(bd(a,b),Q(-1)):[rat(sub(bf(a,b),bf(a,b+2*z)),Q(z)),zero];
 out=pa(out,pm(f,Q((-1n)**BigInt(l)*choose(N,l))));}return out;
}
function pw(a,k){let x=one;for(let j=0;j<k;j++)x=mul(x,a);return x;}
function Qshell(a){
 let out=P0,o=sub(one,mul(Q(1,2),a));
 for(let n=1;n<=2;n++){
  let e=n+1,N=n+4,q=n===1?Q(-21,25):Q(13,25),r=P0;
  for(let j=0;j<=4;j++)r=pa(r,pm(IK(j,e,0,N),mul(Q(2n*choose(4,j)),mul(pw(a,j),pw(o,4-j)))));
  for(let j=0;j<=3;j++){
   let x=pa([mul(bf(1,2*n+3),bf(1,2*N+2)),zero],pm(IK(j+1,e+1,1,N),Q(-1)));
   let f=mul(Q(-2n*BigInt(n+1)*choose(3,j),j+1),mul(pw(a,j+1),pw(o,3-j)));
   r=pa(r,pm(x,f));
  }
  out=pa(out,pm(r,q));
 }
 return pm(out,rat(Q(8,189),bf(1,10)));
}
for(let a of [Q(0),Q(12,25),Q(1,2),Q(1),Q(2)]){
 let r=Qshell(a), co=[-5760,8192,-1248,2048,25], tg=mul(Q(1,1182720),co.map((x,j)=>mul(Q(x),pw(a,j))).reduce(add,zero));
 if(!eq(r[0],tg)||!eq(r[1],zero))throw Error('quadratic polynomial or cancellation mismatch');
}
let upper=Q(-22503,18923520); // (25/16+256+4096-5760)/1182720
let exactUpper=rat(add(add(add(Q(25,16),Q(256)),Q(4096)),Q(-5760)),Q(1182720));
if(!eq(upper,exactUpper)||!gt(Q(-1,1000),upper))throw Error('quadratic sign on compact source bracket');
console.log('Exact shell-zero Q quartic; every log2 contribution cancels, and Q<-1/1000 on [12/25,1/2].');

function Ang(a,k,j){let x=Q(0),o=sub(Q(1),mul(Q(1,2),a));for(let i=0;i<=k;i++)x=add(x,mul(mul(Q(choose(k,i)),mul(pw(a,i),pw(o,k-i))),bf(3+2*(j+i),3)));return x}
function rem(a){let A=Ang(a,4,0),B1=Ang(a,3,1);return [mul(Q(256,1260),sub(A,mul(a,B1))),mul(Q(5,48),add(mul(Q(-29,50),A),mul(Q(16,25),mul(a,B1))))];}
function cs(a){let cn=[1040,-2016,24,-504,-15];return mul(Q(1,80640),cn.map((x,i)=>mul(Q(x),pw(a,i))).reduce(add,Q(0)));}
function det(a){let [c,q]=rem(a),[x,y]=Qshell(a);if(!eq(y,Q(0)))throw Error('log2');return sub(mul(x,c),mul(cs(a),q));}
const c=[-80230400,-14610432,-46258432,35709440,4575888,9919648,1900296,406344,3465];
for(let i=0;i<=8;i++){let a=Q(i,4),r=mul(Q(1,3051985305600n),c.map((x,j)=>mul(Q(x),pw(a,j))).reduce(add,Q(0)));if(!eq(det(a),r))throw Error('determinant identity');}
if(c.slice(0,3).some(x=>x>=0)||c.slice(3).some(x=>x<=0)||!gt(Q(0),det(Q(7,5)))||!gt(det(Q(29,20)),Q(0)))throw Error('Descartes/bracket signs');
console.log('Near-origin-plus-remote exact limiting determinant: unique simple positive root in (7/5,29/20).');
