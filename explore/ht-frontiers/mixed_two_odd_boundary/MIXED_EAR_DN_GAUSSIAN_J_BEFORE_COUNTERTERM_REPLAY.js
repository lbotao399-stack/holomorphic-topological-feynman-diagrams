
let g=(a,b)=>b?g(b,a%b):a<0n?-a:a;let R=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);let k=g(n,d);return [n/k,d/k]};let add=(a,b)=>R(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),sub=(a,b)=>add(a,[-b[0],b[1]]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]),p=(a,n)=>R(a[0]**BigInt(n),a[1]**BigInt(n)),lt=(a,b)=>a[0]*b[1]<a[1]*b[0],min=(a,b)=>lt(a,b)?a:b,max=(a,b)=>lt(a,b)?b:a;
let o=R(1),h=R(1,2),z=R(0),two=R(2),mul4=x=>mul(R(4),x);
function mass(a,b,k){return div(sub(div(o,p(add(o,a),k)),b?div(o,p(add(o,b),k)):z),R(k))}
for(let [a,b] of [[12,16],[16,20]]) {
 let A=R(a,20),B=R(b,20),D=z,S=z,s=z,M=z;
 for (let it of [1,2,3,4,6,8,12,16,24,32,48,64]) {
  let t=R(it,32),L=mul(B,t),l=mul(A,s),e=max(z,sub(o,mul4(L))),E=div(mul4(l),add(o,mul4(l))),H=max(z,sub(two,mul4(L))),V=z,W=z;
  for(let j=0;j<48;j++){
   let x=R(j,48),y=R(j+1,48),d=min(mul(x,sub(o,x)),mul(y,sub(o,y))),m=max(p(sub(o,mul(two,x)),2),p(sub(o,mul(two,y)),2)),q=div(L,add(L,d)),gauss=sub(o,mul(q,m));
   let F4=div(sub(p(add(h,y),5),p(add(h,x),5)),R(5)),F3=div(sub(p(add(h,y),4),p(add(h,x),4)),R(4));
   V=add(V,mul(F4,mul(h,add(sub(o,q),mul(e,gauss)))));
   W=add(W,mul(F3,add(mul(j>=24?E:o,sub(o,div(q,R(3)))),mul(mul(e,min(mul(two,x),o)),gauss))));
  }
  D=add(D,mul(mul(V,H),mass(s,t,4)));
  S=add(S,mul(mul(W,H),mass(s,t,3)));
  s=t;
 }

 function rootFloor(n){let x=1n<<BigInt(Math.ceil(n.toString(2).length/2)),y;while((y=(x+n/x)/2n)<x)x=y;return x}
 const K=1000000n;
 function invSqrtUpper(a){let k=rootFloor(K*K*a[0]/a[1]);return R(K,k)}
 function eps(L){return add(o,add(mul4(L),mul(R(8),p(L,2))))}
 s=z;
 const cap=R(251,100);
 for(let it of [1,2,3,4,6,8,12,16,24,32,48,64,96,128,192,256,384,512]){
   let t=R(it,64),L=mul(A,s),angular=cap;
   if(s[0]) {
     angular=z;
     for(let j=0;j<32;j++){
       let x=R(j,32),y=R(j+1,32),d=div(sub(o,p(y,2)),R(4));
       let weight=mul(h,add(sub(p(y,3),p(x,3)),div(sub(p(y,5),p(x,5)),R(20))));
       angular=add(angular,mul(weight,invSqrtUpper(add(L,d))));
     }
     angular=min(angular,cap);
   }
   M=add(M,div(mul(mass(s,t,3),angular),eps(L)));
   s=t;
 }
 M=add(M,div(mul(mass(s,null,3),cap),eps(mul(A,s))));
 let upper=sub(add(R(7,125),max(div(sub(z,D),two),sub(mul(B,M),D))),mul(A,S));
 if(!lt(upper,R(-3,100)))throw Error("band "+a+" "+b);
 console.log(a,b,"PASS");
}
