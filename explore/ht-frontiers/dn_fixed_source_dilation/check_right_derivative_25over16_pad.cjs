console.log(JSON.stringify((()=>{

const g=(x,y)=>y?g(y,x%y):x<0n?-x:x;
function R(a,b=1n){a=BigInt(a);b=BigInt(b);const d=g(a,b)*(b<0n?-1n:1n);return [a/d,b/d];}
const A=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>R(a[0]*b[0],a[1]*b[1]),N=a=>R(-a[0],a[1]),D=(a,b)=>M(a,R(b[1],b[0])),S=(a,b)=>A(a,N(b)),P=(x,n)=>R(x[0]**BigInt(n),x[1]**BigInt(n)),lt=(x,y)=>x[0]*y[1]<y[0]*x[1];
const t=R(16,25),a=A(R(1),P(t,2)),q=D(M(R(2),t),a),p=P(q,2),geom=D(R(1),S(R(1),p)),C=R(16,3),U=R(37);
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
const late=A(M(R(6,1000),A(M(C,M(R(4,5),j1)),M(U,j0))),A(M(C,M(R(32,25),l1)),M(U,l0)));
const v=R(1,65536),h=R(1,256);
const early=A(M(U,A(M(R(2),P(h,3)),M(R(2,3),P(v,3)))),M(C,A(M(R(8,5),P(h,5)),M(R(2),P(v,3)))));
const terms=[zpe,head,count,late,early],caps=[R(243,1000000),R(130,1000000),R(289,1000000),R(88,1000000),R(5,1000000)];
if(!terms.every((x,i)=>lt(x,caps[i])))throw Error("exact term cap failure");
const total=terms.reduce(A,R(0));
if(!lt(total,R(76,100000)))throw Error("analytic pad failure");
return {bounds:terms.map(x=>Number(x[0]*10n**16n/x[1])/1e16),total:Number(total[0]*10n**16n/total[1])/1e16,exactAllCaps:true,checks:[[m,w].map(x=>Number(x[0]*10n**16n/x[1])/1e16),lt(m,R(171,100)),lt(w,R(29729,1000))]};

})()));
