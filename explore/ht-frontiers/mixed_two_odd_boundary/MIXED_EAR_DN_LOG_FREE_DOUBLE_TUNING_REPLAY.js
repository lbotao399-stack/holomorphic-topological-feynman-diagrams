'use strict';
const ab=new ArrayBuffer(8),f=new Float64Array(ab),u=new BigUint64Array(ab);
function U(x){if(!Number.isFinite(x))return x;if(x===0)return Number.MIN_VALUE;f[0]=x;u[0]+=x>0?1n:-1n;return f[0]}
const D=x=>-U(-x), I=x=>[x,x], point=(a,b)=>div(I(a),I(b));
const add=(x,y)=>[D(x[0]+y[0]),U(x[1]+y[1])], neg=x=>[-x[1],-x[0]],sub=(x,y)=>add(x,neg(y));
const mul=(x,y)=>{let p=[x[0]*y[0],x[0]*y[1],x[1]*y[0],x[1]*y[1]].filter(Number.isFinite);if(p.length!==4)throw Error('nonfinite product');return [D(Math.min(...p)),U(Math.max(...p))]};
const div=(x,y)=>{if(y[0]<=0&&y[1]>=0)throw Error('division by zero');return mul(x,[D(1/y[1]),U(1/y[0])])};
const sq=x=>x[0]>=0?[D(x[0]*x[0]),U(x[1]*x[1])]:x[1]<=0?sq(neg(x)):[0,U(Math.max(x[0]*x[0],x[1]*x[1]))];
function rt(x){const a=Math.max(x[0],0),b=Math.max(x[1],0);let l=Math.max(0,D(Math.sqrt(a))),h=b===0?0:U(Math.sqrt(b));while(l>0&&U(l*l)>a)l=Math.max(0,D(l));while(h>0&&D(h*h)<b)h=U(h);return [l,h]}
const pa=(x,k)=>{let z=I(1),q=x;for(;k;k>>=1,q=sq(q))if(k&1)z=mul(z,q);return z};
const two=I(2),one=I(1),half=I(.5),one8=I(.125),one4=I(.25);
const PI4=sub(mul(I(4),atanSeries(point(1,5))),atanSeries(point(1,239)));
function atanPoint(x){
 if(x<0)return neg(atanPoint(-x));
 if(x>1)return sub(mul(two,PI4),atanMon(div(one,I(x))));
 if(x>.4){let y=div(sub(I(x),one),add(I(x),one));return add(PI4,atanSeries(y))}
 return atanSeries(I(x));
}
function atanSeries(y){
 let cur=y,sum=y,yy=sq(y);for(let i=1;i<=30;i++){cur=mul(cur,neg(yy));sum=add(sum,div(cur,I(2*i+1)))}return add(sum,[-2e-24,2e-24]); // |y| <= 3/7, |y|^63/63 < 2e-24
}
function atanMon(y){return [atanPoint(y[0])[0],atanPoint(y[1])[1]]}
function prim(x,j){
 if(j===1){let d=div(x,rt(add(one,sq(x))));return sub(d,div(pa(d,3),I(3)))}
 let z=div(one,add(one,sq(x))),xz=mul(x,z);
 let q=add(add(mul(mul(one4,xz),z),mul(I(.375),xz)),mul(I(.375),atanMon(x)));
 return j===2?q:add(div(mul(xz,sq(z)),I(6)),mul(point(5,6),q));
}
const ipow=(x,j)=>{let d=div(one,add(one,sq(x)));return j%2?mul(pa(d,(j-1)/2),rt(d)):pa(d,j/2)};
const getPrim=(a,b,k,j)=>{
 let len=sub(b,a);
 if(k===0)return len;
 if(!Number.isFinite(k))return [0,0];
 if(k<1e-4)return [mul(len,ipow(mul(I(k),b),j===1?5:j===2?6:8))[0],len[1]];
 let v=div(sub(prim(mul(I(k),b),j),prim(mul(I(k),a),j)),I(k));
 return [Math.max(0,v[0]),Math.min(len[1],Math.max(0,v[1]))];
};
const p=point(21,20), Cmode=process.argv[2]!=="Q", L=Number(process.argv[3]||(Cmode?192:512));
function box(t,r,a,flip){
 let h=add(one,sq(t)), m=div(flip?one:sq(t),h);
 m=[Math.max(0,m[0]),Math.min(1,m[1])];
 let kmin=t[1]===0?0:div(mul(I(r[0]),I(h[0])),I(t[1]))[0], kmax=t[0]===0?Infinity:div(mul(I(r[1]),I(h[1])),I(t[0]))[1];
 kmin=Math.max(0,kmin);
 let F=add(one,mul(a,sub(m,half))),F4=pa(F,4),B=mul(mul(two,a),pa(F,3));
 let W=mul(mul(r,div(two,h)),pa(sub(one,sq(r)),4)), rr=sub(one,sq(r)); rr=[Math.max(0,rr[0]),rr[1]];
 let tot=I(0);
 let side1=sub(p,m),side2=add(p,m); if(side1[0]<=0)throw Error('bad shell');
 for(let j of Cmode?[1]:[2,3]){
  const it=j===1?3:j===2?4:6;
  let y=add(ipow(mul(I(kmin),I(side1[0])),it),ipow(mul(I(kmin),I(side2[0])),it));
  let z= kmax===Infinity?I(0):add(ipow(mul(I(kmax),I(side1[1])),it),ipow(mul(I(kmax),I(side2[1])),it));
  let X=[z[0],y[1]];
  let v0=getPrim(sub(I(p[1]),I(m[0])),add(I(p[1]),I(m[0])),kmax,j)[0];
  let v1=getPrim(sub(I(p[0]),I(m[1])),add(I(p[0]),I(m[1])),kmin,j)[1];
  let Z=[v0,v1];
  let term=sub(mul(F4,X),mul(mul(I(j===1?1.5:j===2?2:3),B),Z));
  let A=j===1?rt(rr):pa(rr,j-1),coef=j===1?one:j===2?point(-21,25):point(13,25);
  tot=add(tot,mul(coef,mul(A,term)));
 }
 return mul(W,tot);
}
function calc(a){
 let X=I(0);
 for(let i=0;i<L;i++)for(let j=0;j<L;j++){
  const t=[D(i/L),U((i+1)/L)],r=[D(j/L),U((j+1)/L)];if(i===0)t[0]=0;if(j===0)r[0]=0;if(i===L-1)t[1]=1;if(j===L-1)r[1]=1;
  X=add(X,add(box(t,r,a,false),box(t,r,a,true)));
 }
 return mul(X,point(1,L*L));
}
if(Cmode){for(let i=0;i<12;i++){let a0=point(28+i,20),a1=point(29+i,20);let X=calc([a0[0],a1[1]]);console.log(i,X);if(!(X[1]<0))throw Error('linear cusp not certified');}}
else {const X=calc(point(7,5));console.log(X);if(!(X[1]<0))throw Error('quadratic not certified');}
