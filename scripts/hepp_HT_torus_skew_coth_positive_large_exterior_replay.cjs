// Exact interval sign cover for large exterior skew radius via collapsed circle sum.
const S=10n**23n;
const F=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b);
const U=(a,b)=>-F(-a,b);
const cr=(a,b=1n)=>[F(a*S,b),U(a*S,b)];
const plus=(x,y)=>[x[0]+y[0],x[1]+y[1]];
const sub=(x,y)=>[x[0]-y[1],x[1]-y[0]];
const min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b;
const mul=(x,y)=>{let v=[x[0]*y[0],x[0]*y[1],x[1]*y[0],x[1]*y[1]];
 return [F(v.reduce(min),S),U(v.reduce(max),S)]};
const div=(x,y)=>{
 if(y[0]<=0n&&y[1]>=0n)throw Error("zero divisor");
 let l=[],u=[];for(const a of x)for(const b of y){const n=b<0n?-a*S:a*S,d=b<0n?-b:b;l.push(F(n,d));u.push(U(n,d));}
 return [l.reduce(min),u.reduce(max)];
};
const squ=x=>mul(x,x);
function sqrt(n){if(n===0n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}
const one=cr(1n),two=cr(2n),four=cr(4n),zero=cr(0n);
const pi=[314159265358979323846264n,314159265358979323846265n];
function expNeg(y){
 if(y>=40n*S)return [0n,1000000n]; // 1e-17
 const x=div([y,y],cr(64n));
 let p=one,sum=one,lo=0n,hi=0n;
 for(let j=1;j<=30;j++){p=div(mul(p,x),cr(BigInt(j)));sum=j%2?sub(sum,p):plus(sum,p);
 if(j===29)lo=sum[0];if(j===30)hi=sum[1]}
 let a=[lo,hi];for(let j=0;j<6;j++)a=squ(a);return a;
}
function coth(y){
 const a=expNeg(y[1]),b=expNeg(y[0]),e=[a[0],b[1]];
 return plus(one,div(mul(two,e),sub(one,e)));
}
const q=(u,v)=>BigInt(9*u*u+60*u*v+400*v*v);
const R0=17,R=16,E=[];
for(let u=-8*R0;u<=8*R0;u++)for(let v=-2*R0;v<=2*R0;v++)
 if(u!==v&&q(u,v)<=400n*BigInt(R0)**2n)E.push([q(u+1,v+1),q(u,v+1),q(u,v),BigInt(u-v)]);
const roots=new Map();
function root(k){if(!roots.has(k)){
 const z=k*(S/20n)**2n,r=sqrt(z);roots.set(k,[r,r*r===z?r:r+1n]);}
 return roots.get(k)}
const data=E.map(([A,B,C,w])=>({A,B,C,w,dA:root(A),dB:root(B),c:root(C),AB:cr(B-A,400n)}));
const tail=U(400n*S,BigInt(R)**3n);
function cell(lo,hi,den){
 const rho=[cr(BigInt(lo),BigInt(den))[0],cr(BigInt(hi),BigInt(den))[1]];
 const h=div(one,rho),h2=squ(h),co=new Map(),tt=mul(mul(two,pi),rho);
 function cv(k){if(!co.has(k))co.set(k,coth(mul(tt,root(k))));return co.get(k)}
 let sum=zero;
 for(const {A,B,C,w,dA,dB,c,AB} of data){
  const cb=cv(C), eA=plus(squ(plus(c,dA)),h2),eB=plus(squ(plus(c,dB)),h2);
  const leading=div(mul(cb,plus(plus(dA,dB),mul(two,c))),mul(mul(mul(four,c),plus(dA,dB)),mul(eA,eB)));
  function rem(k,d,e){
   if(k===C)return zero;
   if(k===0n)return div([-h[1],-h[0]],mul(mul(two,pi),squ(e)));
   const G=mul(plus(squ(sub(c,d)),h2),e);
   return div(mul(d,sub(cb,cv(k))),mul(two,G));
  }
  const val=plus(leading,div(sub(rem(A,dA,eA),rem(B,dB,eB)),AB));
  sum=plus(sum,mul(cr(w),val));
 }
 return {lo,hi,lower:sum[0]-tail,upper:sum[1]+tail};
}
function cover(lo,hi,den){
const good=[],bad=[];
function rec(l,r){let a=cell(l,r,den);if(a.lower>0n){good.push({...a,lower:String(a.lower),upper:String(a.upper)});return}
if(r-l<=1){bad.push({...a,lower:String(a.lower),upper:String(a.upper)});return}
let k=Math.floor((l+r)/2);rec(l,k);rec(k,r)}
rec(lo,hi);return {good,bad};
}
const pieces=[[300,365],[365,431],[431,562],[562,825],[825,1350],[1350,2400]];
let edge=300;const values=[];
for(const [a,b] of pieces){if(a!==edge||b<=a)throw Error("coverage");edge=b;let r=cell(a,b,100);if(r.lower<=0n)throw Error("nonpositive");values.push({...r,lower:String(r.lower),upper:String(r.upper)});}
if(edge!==2400)throw Error("coverage end");
const report={scale:String(S),tail:String(tail),R0,reps:E.length,pieces:values};
if(typeof console!=="undefined")console.log(JSON.stringify(report));