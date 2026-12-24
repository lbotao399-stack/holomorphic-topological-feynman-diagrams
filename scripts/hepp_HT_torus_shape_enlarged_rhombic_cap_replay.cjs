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

const q=(u,v)=>BigInt(400*u*u+60*u*v+400*v*v),R0=90,R=89,E=[];
for(let u=-2*R0;u<=2*R0;u++)for(let v=-2*R0;v<u;v++)
 if(q(u,v)<=400n*BigInt(R0)**2n)E.push([q(u+1,v+1),q(u,v+1),q(v,u+1),q(u,v),BigInt(u-v)]);
const roots=new Map();
function root(k){if(!roots.has(k)){
 const z=k*(S/20n)**2n,r=sqrt(z);roots.set(k,[r,r*r===z?r:r+1n]);}
 return roots.get(k)}
const knots=[140,143,146,150,154,160,166,172,180,188,200,212,224,240,260,288,320,360,400,460,532,620,720,840,1000,1200,1440,1720,2040,2400];
const stabTail=U(2n*S,BigInt(R)**2n);
function at(num){
 const rho=cr(BigInt(num),400n),h=div(one,rho),h2=squ(h),ct=new Map(),tt=mul(mul(two,pi),rho);
 function cv(k){if(!ct.has(k))ct.set(k,coth(mul(tt,root(k))));return ct.get(k)}
 function W(A,B,C){
  const a=root(A),b=root(B),c=root(C),cab=plus(a,b),cb=cv(C),eA=plus(squ(plus(c,a)),h2),eB=plus(squ(plus(c,b)),h2);
  const lead=div(mul(cb,plus(cab,mul(two,c))),mul(mul(mul(four,c),cab),mul(eA,eB)));
  function rem(k,d,e){
   if(k===C)return zero;
   if(k===0n)return div([-h[1],-h[0]],mul(mul(two,pi),squ(e)));
   const G=mul(plus(squ(sub(c,d)),h2),e);
   return div(mul(d,sub(cb,cv(k))),mul(two,G));
  }
  return plus(lead,div(sub(rem(A,a,eA),rem(B,b,eB)),cr(B-A,400n)));
 }
 let T=0n,Bnd=0n;
 for(const [A,B,C0,C,d] of E){
  const l=B===A ? [W(A,B+1n,C)[0],W(A,B-1n,C)[1]] : W(A,B,C);
  const r=C0===A ? [W(A,C0+1n,C)[0],W(A,C0-1n,C)[1]] : W(A,C0,C);
  T+=d*max(0n,l[0]-r[1]);Bnd+=d*(l[1]+r[1]);
 }
 return {num,T:String(T),Sbound:String(Bnd+stabTail)};
}
const nodes=knots.map(at),ratios=[];
for(let i=1;i<nodes.length;i++){
 const p=nodes[i-1],q=nodes[i],ln=BigInt(p.T)*BigInt(p.num)**3n,un=BigInt(q.Sbound)*BigInt(q.num)**3n,ratio=F(S*ln,un);
 if(ratio<=113n*S/1000n)throw Error("ratio failed: "+[p.num,q.num,ratio]);
 ratios.push({lo:p.num,hi:q.num,lower:String(ratio)});
}
const report={scale:String(S),denom:400,R0,reps:E.length,tail:String(stabTail),nodes,ratios,worst:ratios.reduce((a,b)=>BigInt(a.lower)<BigInt(b.lower)?a:b)};
if(typeof console!=="undefined")console.log(JSON.stringify(report));