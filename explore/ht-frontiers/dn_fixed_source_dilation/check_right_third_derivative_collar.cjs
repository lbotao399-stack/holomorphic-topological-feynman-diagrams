'use strict';
console.log(JSON.stringify((()=>{
const g=(x,y)=>y?g(y,x%y):x<0n?-x:x;
function R(a,b=1n){a=BigInt(a);b=BigInt(b);const d=g(a,b)*(b<0n?-1n:1n);return [a/d,b/d];}
const A=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>R(a[0]*b[0],a[1]*b[1]),N=a=>R(-a[0],a[1]),D=(a,b)=>M(a,R(b[1],b[0])),S=(a,b)=>A(a,N(b)),P=(x,n)=>R(x[0]**BigInt(n),x[1]**BigInt(n)),lt=(x,y)=>x[0]*y[1]<y[0]*x[1];

const l=R(31,50),u=R(16,25),a=A(R(1),P(l,2)),q=D(M(R(2),u),A(R(1),P(u,2))),p=P(q,2),geom=D(R(1),S(R(1),p));
const C=R(16,3),Ut=R(37),Utt=R(400),Cd=R(7,5),pi=R(22,7),sp=R(9,5),ein=R(3,8);
function U3ray(v){
 return A(M(D(Cd,R(2)),A(A(D(R(250),P(l,3)),D(M(R(132),ein),M(P(l,2),v))),A(D(R(27),M(l,P(v,2))),D(R(18),P(v,3))))),
   M(R(5,4),A(A(D(M(R(57),sp),P(l,3)),D(M(R(42),sp),M(P(l,2),v))),A(D(M(R(27),sp),M(l,P(v,2))),D(M(R(18),pi),P(v,3))))));
}
const U3=A(U3ray(S(R(1),u)),U3ray(A(R(1),l)));
function sqrtFloor(n){let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
function rt(n){return R(sqrtFloor(BigInt(n)*10000n)+1n,100);}
const gam=R(72,100),bet=R(91,100);
function terms(n,s1,s2){
 const k=A(A(M(gam,R(n)),bet),M(bet,s1)),k3=A(A(M(gam,R(n)),bet),M(M(bet,R(174,100)),s1));
 const g2=A(D(R(n),P(l,2)),D(M(R(2),s2),a));
 return [R(1),k,A(P(k,2),g2),A(A(P(k3,3),M(R(3),M(k,g2))),D(R(2*n),P(l,3)))];
}
// cA_j via exact even binomial transform of rising Beta(3/2,7/2) moments.
const X=[R(1)];
for(let r=1;r<=96;r++)X.push(M(X[r-1],R(2*r+1,2*(r+4))));
function CA(j){
 let v=R(0),c=1n,b=1n,n=2*j;
 for(let k=0;k<=n;k++){v=A(v,M(X[k],R(c*b)));if(k<n){c=c*BigInt(n-k)/BigInt(k+1);b*=-2n;}}
 return v;
}
const vals=[R(0),R(0),R(0),R(0)];
for(let j=0;j<=48;j++){
 const n=2*j,H=terms(n,rt(n+1),rt((n+1)*(n+2))),w=D(M(CA(j),P(p,j)),a);
 for(let k=0;k<=3;k++)vals[k]=A(vals[k],M(w,H[k]));
}
const B=CA(48);
for(let k=0;k<=3;k++){
 let h=Array.from({length:4},(_,j)=>{const n=98+2*j;return terms(n,R(11*n,100),R(n+2))[k];}),v=R(0),j=0;
 while(h.length){v=A(v,M(h[0],M(P(p,j),P(geom,j+1))));h=h.slice(1).map((x,l)=>S(x,h[l]));j++;}
 vals[k]=A(vals[k],M(D(M(B,P(p,49)),a),v));
}
const U=A(A(M(C,vals[3]),M(R(3),M(Ut,vals[2]))),A(M(R(3),M(Utt,vals[1])),M(U3,vals[0])));
const F=x=>Number(x[0]*1000000n/x[1])/1000000;
const I1=A(M(C,vals[1]),M(Ut,vals[0])),I2=A(A(M(C,vals[2]),M(M(R(2),Ut),vals[1])),M(Utt,vals[0]));
const F3=A(A(M(P(u,6),U),M(M(R(6),P(u,5)),I2)),M(M(R(6),P(u,4)),I1));
if(!lt(U,R(20526))||!lt(F3,R(2100)))throw Error("third derivative cap");
return {U3:F(U3),M:vals.map(F),I1:F(I1),I2:F(I2),I3:F(U),F3:F(F3),exact:true};
})()));
