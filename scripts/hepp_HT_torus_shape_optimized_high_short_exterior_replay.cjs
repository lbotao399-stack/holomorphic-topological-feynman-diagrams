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

const NN=10000n,D=400n*NN,K=cr(262n,1000n),h2=cr(49n,400n);
const ab=x=>max(-x[0],x[1]);
function ex(x){const a=expNeg(x[1]),b=expNeg(x[0]);return [a[0],b[1]];}
function inverse(k,i,j){
 const m=9n*NN+391n*BigInt(k), c=30n*NN,det=m*D-c*c;
 return {q:cr(D*(D*i*i-2n*c*i*j+m*j*j),det),n:cr(D*((D+c)*i-(m+c)*j),det)};
}
function posbound(lo,hi,L0){const L=cr(BigInt(L0));
 const m0=9n*NN+391n*BigInt(lo),m1=9n*NN+391n*BigInt(hi),c=30n*NN;
 const maxD=cr(m1+D+2n*c,D);
 const kpden=sub(one,mul(maxD,h2));const kp=div(K,mul(squ(kpden),kpden));
 const detHi=m1*D-c*c,rootHi=sqrt(detHi*S*S);
 const delta=[F(rootHi,D),U(rootHi+1n,D)];
 let sd=zero,sp=zero;
 for(let i=-40n;i<=40n;i++)for(let j=-40n;j<=40n;j++)if(i||j){
  const I=inverse(lo,i,j),J=inverse(hi,i,j),q=J.q,N=[0n,max(ab(I.n),ab(J.n))],z=div(mul(squ(pi),q),L);
  const w=cr((i+j<0n?-(i+j):i+j)+(j<0n?-j:j));
  const f=plus(div(one,mul(pi,q)),div(mul(mul(mul(two,N),w),plus(one,z)),mul(pi,squ(q))));
  sd=plus(sd,mul(ex(z),f));
 }
 for(let u=-20n;u<=20n;u++)for(let v=-20n;v<=20n;v++)if(u||v){
  const q=cr(m0*u*u+2n*c*u*v+D*v*v,D),
        A0=cr((m0+c)*u+(D+c)*v,D),A1=cr((m1+c)*u+(D+c)*v,D),B=cr(c*u+D*v,D);
  const w=mul(cr(u-v<0n?v-u:u-v),plus([0n,max(ab(A0),ab(A1))],[0n,ab(B)]));
  sp=plus(sp,mul(ex(mul(cr(BigInt(L0),2n),q)),div(w,q)));
 }
 const E=plus(plus(mul(K,plus(sd,cr(1n,1000n))),mul(mul(four,mul(delta,kp)),plus(sp,cr(1n,1000n)))),div(mul(pi,K),L));
 const rr=plus(one,mul(maxD,h2)),C=div(mul(div(pi,four),cr(4572n,10000n)),mul(squ(rr),rr));
 return sub(C,mul(h2,E))[0];
}

const report={N:10000,scale:String(S),hMax:"7/20",bands:[[1000,2000,40],[2000,3000,25],[3000,5000,18],[5000,8000,12],[8000,10000,10]].map(([a,b,L])=>{
 const cells=[];function cover(a,b){let g=posbound(a,b,L);if(g>0n){cells.push({lo:a,hi:b,gap:String(g)});return}
 if(b-a<=1)throw Error("unresolved "+[a,b,g]);
 let m=(a+b)>>1;cover(a,m);cover(m,b)}
 cover(a,b);return {a,b,L,cells,worst:cells.reduce((a,b)=>BigInt(a.gap)<BigInt(b.gap)?a:b)};
})};
if(typeof console!=="undefined")console.log(JSON.stringify(report));