// Exact rational Bernstein proof for the mixed-marker double tuning and negative cubic.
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
const nnn=(a,v)=>Number(a[0])/Number(a[1]);
const cmp=(r,s)=>Math.sign(nnn(sub(r,s)));
const momM=(j,half)=>{let r=half?Q(1,8):Q(1);for(let i=0;i<j;i++)r=mul(r,half?Q(3+2*i,2*(3+i)):Q(i+1,i+2));return r};
// angular half normalizes by pi.
function ang(a,p,m,half){let s=Q(0),x=sub(Q(1),mul(a,Q(1,2)));for(let i=0;i<=p;i++){let v=Q(choose(p,i));for(let z=0;z<i;z++)v=mul(v,a);for(let z=i;z<p;z++)v=mul(v,x);s=add(s,mul(v,momM(i+m,half)))}return s}
// E[t^e (1-R)^f R^g] divided by sqrt pi; odd e2.
function nativeRad(e2,f2,g){let [gamma,p]=G(1+e2);if(p)throw Error('expected integer gamma');let [x,v]=B(1+2*g,10+f2),[y,z]=B(1,10);if(v!==z+2)throw Error('angular not rational');return mul(gamma,rat(x,y))}
const prod=(a,n,...arr)=>arr.reduce((x,y)=>mul(x,y),Q(n));
function calc(a){
let A=ang(a,4,0,false), B=ang(a,3,1,false), E=ang(a,3,0,false), C=sub(E,B), D=sub(E,mul(Q(2),B));
let As=ang(a,4,0,true), Bs=ang(a,3,1,true), Es=ang(a,3,0,true);let cA=mul(Q(1,40),sub(A,prod(a,2,a,B))),qA=mul(Q(48,10395),sub(prod(a,3,a,B),mul(Q(2),A)));
let cB=mul(Q(256,1260),sub(As,mul(a,Bs))),qB=prod(a,1,Q(5,48),add(mul(Q(-29,50),As),prod(a,1,Q(16,25),a,Bs)));
let nat=(n,f,g)=>nativeRad(n,f,g);
const term=(w,n,f,g)=>mul(w,sub(mul(A,nat(n,f,g)),prod(a,2,a,B,nat(n+2,f,g))));
let rA=mul(Q(8,189),[term(j,3,3,0),term(l,5,5,0),term(mul(Q(-1),k),3,1,0),term(mul(Q(2),k),5,1,2),prod(a,-4,a,D,k,nat(5,1,1)),prod(a,2,a,C,k,nat(3,1,0))].reduce(add,Q(0)));
let rB=prod(a,1,Q(5,48),[prod(a,1,sub(j,k),sub(mul(Q(1,2),As),prod(a,1,Q(3,2),a,Bs))),prod(a,1,l,sub(mul(Q(3,4),As),prod(a,1,Q(15,4),a,Bs))),prod(a,1,a,sub(Es,Bs),k)].reduce(add,Q(0)));
return [cA,qA,cB,qB,rA,rB,sub(mul(qA,cB),mul(cA,qB)),sub(mul(rA,cB),mul(cA,rB))];
}

const positive=x=>x[0]>0n,negative=x=>x[0]<0n;
let lo=Q(31,20),hi=Q(8,5);
if(!negative(calc(lo)[6])||!positive(calc(hi)[6]))throw Error('double tuning residual endpoints');
const hull=(ix,N=4)=>{
 let p=ints(N+1,i=>Q(0)), cur=ints(N+1,i=>calc(add(lo,mul(sub(hi,lo),Q(i,N))))[ix]), basis=[Q(1)];
 for(let k=0;k<=N;k++){
  for(let j=0;j<basis.length;j++)p[j]=add(p[j],mul(cur[0],basis[j]));
  cur=cur.slice(1).map((x,i)=>sub(x,cur[i])); let b=ints(basis.length+1,i=>Q(0));
  for(let i=0;i<basis.length;i++){b[i]=add(b[i],mul(basis[i],Q(-k,k+1)));b[i+1]=add(b[i+1],mul(basis[i],Q(N,k+1)))}basis=b;
 }
 return ints(N+1,i=>ints(i+1,j=>mul(p[j],Q(choose(i,j),choose(N,j)))).reduce(add,Q(0)));
}
for(let ix of [0,2,4,5]){let v=hull(ix);if(!v.every(ix===2?positive:negative))throw Error('Bernstein no sign '+ix);console.log(ix,v.map(V))}
console.log('Exact endpoint signs of quadratic mixing determinant; strict Bernstein signs of both linear and cubic components on [31/20,8/5].');
let test=hull(6,8);if(!test.slice(1).every((x,i)=>positive(sub(x,test[i]))))throw Error('quadratic determinant derivative');console.log('positive Bernstein derivative gaps',test.slice(1).map((x,i)=>V(sub(x,test[i]))));
lo=Q(0);hi=Q(31,20);let left=hull(6,8);if(!left.every(negative))throw Error('left global determinant sign');
lo=Q(8,5);hi=Q(2);let right=hull(6,8);if(!right.every(positive))throw Error('right global determinant sign');
console.log('global left/right exterior determinant signs verified',left.map(V),right.map(V));