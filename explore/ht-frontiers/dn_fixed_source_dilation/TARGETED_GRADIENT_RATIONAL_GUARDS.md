# Exact internal gradient pads and joins

Each exact directed arithmetic guard was independently replayed. Run the final left minimum join with the outward upper input `-.00031327686010`. No unverified numerical sign enters the two target joins.

## t101over160-pad

```js
const out=(()=>{

const g=(x,y)=>y?g(y,x%y):x<0n?-x:x;
function R(a,b=1n){a=BigInt(a);b=BigInt(b);const d=g(a,b)*(b<0n?-1n:1n);return [a/d,b/d];}
const A=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>R(a[0]*b[0],a[1]*b[1]),N=a=>R(-a[0],a[1]),D=(a,b)=>M(a,R(b[1],b[0])),S=(a,b)=>A(a,N(b)),P=(x,n)=>R(x[0]**BigInt(n),x[1]**BigInt(n)),lt=(x,y)=>x[0]*y[1]<y[0]*x[1];
const t=R(101,160),a=A(R(1),P(t,2)),q=D(M(R(2),t),a),p=P(q,2),geom=D(R(1),S(R(1),p)),C=R(16,3),U=R(37);
const P4=n=>R(552+1476*(n+1)+741*(n+1)**2);
const G1=n=>A(M(D(R(n),t),P4(n)),M(M(R(n+1),q),P4(n+1)));
const W1=n=>A(D(R(n),t),M(R(n+1),q));
function sum(f){
 let y=Array.from({length:5},(_,j)=>f(2*j)),v=R(0),k=0;
 while(y.length){v=A(v,M(y[0],M(P(p,k),P(geom,k+1))));y=y.slice(1).map((x,j)=>S(x,y[j]));k++;}
 return D(A(M(R(3,10),v),M(R(7,10),f(0))),a);
}
const pe=R(1152n*135n**4n);
const zpe=D(A(M(C,sum(G1)),M(U,sum(P4))),pe);
const m=A(sum(()=>R(1)),D(sum(P4),pe)),w=A(sum(W1),D(sum(G1),pe));
const b=R(1,4096);
const head=A(M(m,A(M(R(850),P(b,2)),M(R(8800,3),P(b,3)))),M(w,A(M(R(24),P(b,2)),M(R(160,3),P(b,3)))));
const f=n=>A(M(C,M(R(82,100),R(n))),U),g1=S(f(104),f(102));
const count=M(D(M(R(91,35700),P(q,102)),a),A(M(f(102),geom),M(g1,M(p,P(geom,2)))));
function expLower(x,N){let term=R(1),v=term;for(let i=1;i<=N;i++){term=M(term,D(x,R(i)));v=A(v,term);}return v;}
function moments(rate){
 const z=R(96),B=D(R(1),rate),E=D(R(1),expLower(M(rate,z),100));
 return [M(E,B),M(E,A(M(z,B),P(B,2)))];
}
const rate=P(S(R(1),t),2);const [j0,j1]=moments(rate),[l0,l1]=moments(A(rate,D(t,R(4))));
const late=A(M(R(6,1000),A(M(C,M(R(1),j1)),M(U,j0))),A(M(C,M(R(101,80),l1)),M(U,l0)));
const v=R(1,65536),h=R(1,256);
const early=A(M(U,A(M(R(2),P(h,3)),M(R(2,3),P(v,3)))),M(C,A(M(R(8,5),P(h,5)),M(R(2),P(v,3)))));
const terms=[zpe,head,count,late,early],caps=[R(240,1000000),R(150,1000000),R(180,1000000),R(80,1000000),R(5,1000000)];
if(!terms.every((x,i)=>lt(x,caps[i])))throw Error("exact term cap failure");
const total=terms.reduce(A,R(0));
if(!lt(total,R(65,100000)))throw Error("analytic pad failure");
return {bounds:terms.map(x=>Number(x[0]*10n**16n/x[1])/1e16),total:Number(total[0]*10n**16n/total[1])/1e16,exactAllCaps:true,checks:[[m,w].map(x=>Number(x[0]*10n**16n/x[1])/1e16),lt(m,R(2)),lt(w,R(40))]};

})(); console.log(JSON.stringify(out));
```

## t101over160-uniform-guards

```js

'use strict';
const R=(x,y=1n)=>[BigInt(x),BigInt(y)],A=(a,b)=>R(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),M=(a,b)=>R(a[0]*b[0],a[1]*b[1]),D=(a,b)=>M(a,R(b[1],b[0])),S=(a,b)=>A(a,R(-b[0],b[1])),P=(a,n)=>R(a[0]**BigInt(n),a[1]**BigInt(n)),lt=(a,b)=>a[0]*b[1]<b[0]*a[1];
const t=R(101,160),a=A(R(1),P(t,2)),q=D(M(R(2),t),a),gamma=D(S(R(1),P(t,2)),M(t,a)),nu=[S(R(1),t),A(R(1),t)],pi=R(22,7),Cd=M(R(227,512),pi);
let G=R(0),U=R(0);
for(const u of nu){
 G=A(G,M(M(R(1,2),Cd),A(D(R(3),t),D(R(3,4),u))));
 U=A(U,M(R(5,4),A(D(pi,u),D(R(27,10),t))));
}
const score=A(gamma,M(R(1,10),q)),pois=D(R(2),M(t,R(96))),needed=P(S(M(R(2),t),R(1)),2);
const Cn=(n,k)=>{let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a;},Cat=j=>Cn(2*j,j)/BigInt(j+1);
const C30=R(4n*(4n*Cat(30)+Cat(31)),5n*4n**31n);
if(!lt(A(G,U),R(37))||!lt(score,R(82,100))||!lt(pois,needed)||!lt(C30,R(6,1000)))throw Error('target analytic uniform constants');
const num=x=>Number(x[0])/Number(x[1]);console.log(JSON.stringify({U_t_upper:num(A(G,U)),countScoreFactor:num(score),poissonSquareGuard:[num(pois),num(needed)],cA30:num(C30)}));

```

## t101over160-minimum-join

```js

'use strict';
const R=(a,b=1n)=>[BigInt(a),BigInt(b)],A=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>R(a[0]*b[0],a[1]*b[1]),S=(a,b)=>A(a,R(-b[0],b[1])),lt=(a,b)=>a[0]*b[1]<b[0]*a[1],P=(a,n)=>R(a[0]**BigInt(n),a[1]**BigInt(n));
const dec=x=>{const [a,b]=x.split('.');return R(BigInt(a+b),10n**BigInt(b.length));};
const a=R(25,16),d=R(175,40064),mid=A(a,M(R(9,2),d)),wt=R(160,101),U=R(12661,8000),
 pad=A(dec('.004510761702'),dec('.006726862376')),
 h=A(dec('.16619733097409'),pad), slope=dec('7.03358206260047'),
 Iup=A(M(S(wt,U),h),M(M(R(1,2),slope),S(P(S(wt,mid),2),P(S(U,mid),2)))),
 lower=S(dec('.00028868499896'),Iup);
if(!lt(mid,U)||!lt(U,wt)||!lt(wt,A(a,M(R(5),d))))throw Error('wrong W4 subinterval');
if(!lt(dec('.00000327635'),lower))throw Error('positive gradient unavailable');
const g=(a,b)=>{while(b){let c=a%b;a=b;b=c;}return a<0n?-a:a;};
const show=x=>{const y=g(x[0],x[1]);return {num:String(x[0]/y),den:String(x[1]/y),value:Number(x[0])/Number(x[1])};};
console.log(JSON.stringify({U:show(U),integratedHessianUpper:show(Iup),gradientLower:show(lower)}));
```

## t51over80-pad

```js
const out=(()=>{

const g=(x,y)=>y?g(y,x%y):x<0n?-x:x;
function R(a,b=1n){a=BigInt(a);b=BigInt(b);const d=g(a,b)*(b<0n?-1n:1n);return [a/d,b/d];}
const A=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>R(a[0]*b[0],a[1]*b[1]),N=a=>R(-a[0],a[1]),D=(a,b)=>M(a,R(b[1],b[0])),S=(a,b)=>A(a,N(b)),P=(x,n)=>R(x[0]**BigInt(n),x[1]**BigInt(n)),lt=(x,y)=>x[0]*y[1]<y[0]*x[1];
const t=R(51,80),a=A(R(1),P(t,2)),q=D(M(R(2),t),a),p=P(q,2),geom=D(R(1),S(R(1),p)),C=R(16,3),U=R(37);
const P4=n=>R(552+1476*(n+1)+741*(n+1)**2);
const G1=n=>A(M(D(R(n),t),P4(n)),M(M(R(n+1),q),P4(n+1)));
const W1=n=>A(D(R(n),t),M(R(n+1),q));
function sum(f){
 let y=Array.from({length:5},(_,j)=>f(2*j)),v=R(0),k=0;
 while(y.length){v=A(v,M(y[0],M(P(p,k),P(geom,k+1))));y=y.slice(1).map((x,j)=>S(x,y[j]));k++;}
 return D(A(M(R(3,10),v),M(R(7,10),f(0))),a);
}
const pe=R(1152n*135n**4n);
const zpe=D(A(M(C,sum(G1)),M(U,sum(P4))),pe);
const m=A(sum(()=>R(1)),D(sum(P4),pe)),w=A(sum(W1),D(sum(G1),pe));
const b=R(1,4096);
const head=A(M(m,A(M(R(850),P(b,2)),M(R(8800,3),P(b,3)))),M(w,A(M(R(24),P(b,2)),M(R(160,3),P(b,3)))));
const f=n=>A(M(C,M(R(82,100),R(n))),U),g1=S(f(104),f(102));
const count=M(D(M(R(91,35700),P(q,102)),a),A(M(f(102),geom),M(g1,M(p,P(geom,2)))));
function expLower(x,N){let term=R(1),v=term;for(let i=1;i<=N;i++){term=M(term,D(x,R(i)));v=A(v,term);}return v;}
function moments(rate){
 const z=R(96),B=D(R(1),rate),E=D(R(1),expLower(M(rate,z),100));
 return [M(E,B),M(E,A(M(z,B),P(B,2)))];
}
const rate=P(S(R(1),t),2);const [j0,j1]=moments(rate),[l0,l1]=moments(A(rate,D(t,R(4))));
const late=A(M(R(6,1000),A(M(C,M(R(1),j1)),M(U,j0))),A(M(C,M(R(51,40),l1)),M(U,l0)));
const v=R(1,65536),h=R(1,256);
const early=A(M(U,A(M(R(2),P(h,3)),M(R(2,3),P(v,3)))),M(C,A(M(R(8,5),P(h,5)),M(R(2),P(v,3)))));
const terms=[zpe,head,count,late,early],caps=[R(260,1000000),R(150,1000000),R(250,1000000),R(100,1000000),R(5,1000000)];
if(!terms.every((x,i)=>lt(x,caps[i])))throw Error("exact term cap failure");
const total=terms.reduce(A,R(0));
if(!lt(total,R(70,100000)))throw Error("analytic pad failure");
return {bounds:terms.map(x=>Number(x[0]*10n**16n/x[1])/1e16),total:Number(total[0]*10n**16n/total[1])/1e16,exactAllCaps:true,checks:[[m,w].map(x=>Number(x[0]*10n**16n/x[1])/1e16),lt(m,R(2)),lt(w,R(40))]};

})(); console.log(JSON.stringify(out));
```

## t51over80-uniform-guards

```js

'use strict';
const R=(x,y=1n)=>[BigInt(x),BigInt(y)],A=(a,b)=>R(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),M=(a,b)=>R(a[0]*b[0],a[1]*b[1]),D=(a,b)=>M(a,R(b[1],b[0])),S=(a,b)=>A(a,R(-b[0],b[1])),P=(a,n)=>R(a[0]**BigInt(n),a[1]**BigInt(n)),lt=(a,b)=>a[0]*b[1]<b[0]*a[1];
const t=R(51,80),a=A(R(1),P(t,2)),q=D(M(R(2),t),a),gamma=D(S(R(1),P(t,2)),M(t,a)),nu=[S(R(1),t),A(R(1),t)],pi=R(22,7),Cd=M(R(227,512),pi);
let G=R(0),U=R(0);
for(const u of nu){
 G=A(G,M(M(R(1,2),Cd),A(D(R(3),t),D(R(3,4),u))));
 U=A(U,M(R(5,4),A(D(pi,u),D(R(27,10),t))));
}
const score=A(gamma,M(R(1,10),q)),pois=D(R(2),M(t,R(96))),needed=P(S(M(R(2),t),R(1)),2);
const Cn=(n,k)=>{let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a;},Cat=j=>Cn(2*j,j)/BigInt(j+1);
const C30=R(4n*(4n*Cat(30)+Cat(31)),5n*4n**31n);
if(!lt(A(G,U),R(37))||!lt(score,R(82,100))||!lt(pois,needed)||!lt(C30,R(6,1000)))throw Error('target analytic uniform constants');
const num=x=>Number(x[0])/Number(x[1]);console.log(JSON.stringify({U_t_upper:num(A(G,U)),countScoreFactor:num(score),poissonSquareGuard:[num(pois),num(needed)],cA30:num(C30)}));

```

## t51over80-minimum-join

```js

'use strict';
const R=(a,b=1n)=>[BigInt(a),BigInt(b)], G=(a,b)=>{while(b){const c=a%b;a=b;b=c;}return a<0n?-a:a;},mk=(a,b)=>{const g=G(a,b)*(b<0n?-1n:1n);return[a/g,b/g];};
const A=(a,b)=>mk(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>mk(a[0]*b[0],a[1]*b[1]),S=(a,b)=>A(a,R(-b[0],b[1])),D=(a,b)=>M(a,R(b[1],b[0])),lt=(a,b)=>a[0]*b[1]<b[0]*a[1];
const dec=x=>{const [a,b]=x.split('.');return R(BigInt(a+b),10n**BigInt(b.length));};
const a=R(25,16),d=R(175,40064),half=R(1,2),zero=R(0),pad=A(dec('.004510761702'),dec('.006726862376')),wstar=R(80,51);
const x=process.argv[2],p=dec(x);if(!lt(p,zero))throw Error("gradient upper not negative");
const rows=[
 ['.17846915507995','-8.59444570183008','8.03745952917090'],
 ['.17527066214938','-8.32531012812092','7.77025974697964'],
 ['.17216084218746','-8.06708236641587','7.51426902062539'],
 ['.16913383686393','-7.81918905630401','7.26887347196028'],
 ['.16619733097409','-7.58112268965783','7.03358206260047'],
 ['.16335212274764','-7.35245338860672','6.80796293771248'],
 ['.16056881292580','-7.13274156426903','6.59161097785241'],
 ['.15786685680339','-6.92164043616469','6.38403279750671']
].map(row=>row.map(dec));
function HessMass(v){
 let total=R(0);
 for(let j=0;j<8;j++){
  const l=A(a,M(R(j),d)),r=A(l,d),m=A(l,M(half,d)),L=lt(l,wstar)?wstar:l,U=lt(r,v)?r:v;
  if(!lt(L,U))continue;
  const [h,p,q]=rows[j],a0=S(L,m),b0=S(U,m);
  let z=M(S(U,L),A(h,pad));
  if(lt(a0,zero)){const t=lt(b0,zero)?b0:zero;z=A(z,M(M(half,p),S(M(t,t),M(a0,a0))));}
  if(lt(zero,b0)){const t=lt(zero,a0)?a0:zero;z=A(z,M(M(half,q),S(M(b0,b0),M(t,t))));}
  total=A(total,z);
 }
 return total;
}
const j=1570250, den=1000000;
const W=mk(BigInt(j),BigInt(den)),gr=A(p,HessMass(W));
if(!lt(gr,zero)||!lt(wstar,W))throw Error("no advanced negative derivative point");
const out=z=>({num:String(z[0]),den:String(z[1]),value:Number(z[0])/Number(z[1])});
console.log(JSON.stringify({leftWidth:out(W),gradientUpper:out(gr),anchorUpper:out(p)}));

```
