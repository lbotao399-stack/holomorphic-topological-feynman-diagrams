// Exact short-radius Poisson estimate for the fixed skew torus.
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

const L=cr(200n),K=cr(262n,1000n),hh=cr(27n,100n),h2=squ(hh);
const Kp=div(K,mul(squ(sub(one,mul(cr(121n,100n),h2))),sub(one,mul(cr(121n,100n),h2))));
function ex(x){const a=expNeg(x[1]),b=expNeg(x[0]);return [a[0],b[1]];}
const abs=x=>x<0n?-x:x;
let d=[0n,0n],p=[0n,0n];
for(let i=-40n;i<=40n;i++)for(let j=-40n;j<=40n;j++)if(i||j){
 const q=cr(1600n*i*i-240n*i*j+36n*j*j,27n),n=cr(abs(1720n*i-156n*j),27n);
 const z=div(mul(squ(pi),q),L),dd=addterm(q,n,abs(i+j)+abs(j),z);
 d=plus(d,mul(ex(z),dd));
}
function addterm(q,n,w,z){
 return plus(div(one,mul(pi,q)),div(mul(mul(mul(two,n),cr(w)),plus(one,z)),mul(pi,squ(q))));
}
for(let u=-10n;u<=10n;u++)for(let v=-10n;v<=10n;v++)if(u||v){
 const q=cr(9n*u*u+60n*u*v+400n*v*v,400n);
 const k=cr(abs(u-v)*(abs(39n*u+430n*v)+abs(30n*u+400n*v)),400n);
 p=plus(p,mul(ex(mul(cr(100n),q)),div(k,q)));
}
const ED=mul(K,plus(d,cr(1n,1000n)));
const EP=mul(mul(cr(52n,100n),Kp),plus(p,cr(1n,1000n))); // 4 Delta < .52
const EC=div(mul(pi,K),L);
const E=plus(plus(ED,EP),EC);
const scale=sub(one,zero);
const rr=plus(one,mul(cr(121n,100n),h2));
const C=div(mul(div(pi,four),cr(4572n,10000n)),mul(squ(rr),rr));
const gap=sub(C,mul(h2,E));
if(gap[0]<=0n)throw Error("nonpositive proof");
const report={scale:String(S),EDupper:String(ED[1]),EPupper:String(EP[1]),ECupper:String(EC[1]),Eupper:String(E[1]),Clower:String(C[0]),gapLower:String(gap[0]),L:200,rhoMax:0.27,dualBox:40,primalBox:10};
if(typeof console!=="undefined")console.log(JSON.stringify(report));