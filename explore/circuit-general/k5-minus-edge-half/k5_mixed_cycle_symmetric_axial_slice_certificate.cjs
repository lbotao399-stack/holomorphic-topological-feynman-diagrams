function axialSlice(N=72){
const D=10n**65n;function floor(a,b){if(b<0n)return floor(-a,-b);let x=a/b;return a<0n&&a%b?x-1n:x}const ceil=(a,b)=>-floor(-a,b),I=(n,d=1)=>[floor(BigInt(n)*D,BigInt(d)),ceil(BigInt(n)*D,BigInt(d))],q0=I(0),q1=I(1);
const A=(a,b)=>[a[0]+b[0],a[1]+b[1]],S=(a,b)=>[a[0]-b[1],a[1]-b[0]];function M(a,b){let r=a.flatMap(x=>b.map(y=>x*y)).sort((x,y)=>x<y?-1:x>y?1:0);return [floor(r[0],D),ceil(r[3],D)];}
const sc=(a,n,d=1)=>M(a,I(n,d));function inv(a){if(a[0]<=0n)throw Error("inverse interval not positive");return [floor(D*D,a[1]),ceil(D*D,a[0])];}
function isqrt(n){if(n<2n)return n;let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let b=(a+n/a)>>1n;if(b>=a)return a;a=b;}}
const sqrt=a=>[isqrt(a[0]*D),isqrt(a[1]*D)+1n], sum=a=>a.reduce(A,q0);
function atanInv(m){let a=q0,p=BigInt(m),u=p;for(let k=0;k<130;k++){a=A(a,I(k%2?-1:1,BigInt(2*k+1)*u));u*=p*p;}let e=ceil(D,261n*u);return [a[0]-e,a[1]+e];}
function log2(){let a=q0,u=3n;for(let k=0;k<100;k++){a=A(a,I(2,BigInt(2*k+1)*u));u*=9n;}let e=ceil(18n*D,8n*201n*u);return [a[0],a[1]+e];}
const P=S(sc(atanInv(5),16),sc(atanInv(239),4)),Theta=S(sc(P,1,2),atanInv(2)),Lg=sc(log2(),3),sqrt5=sqrt(I(5)),sqrtP=sqrt(P);
const c=n=>[I(n),...Array(N).fill(q0)], add=(a,b)=>a.map((x,i)=>A(x,b[i])),sub=(a,b)=>a.map((x,i)=>S(x,b[i])),scale=(a,n,d=1)=>a.map(x=>sc(x,n,d));function mul(a,b){return a.map((_,i)=>sum(Array.from({length:i+1},(_,j)=>M(a[j],b[i-j]))));}
function recip(a){const b=[inv(a[0])];for(let i=1;i<=N;i++)b.push(sc(M(b[0],sum(Array.from({length:i},(_,j)=>M(a[i-j],b[j])))),-1));return b;}
const dd=c(0);dd[1]=q1;const h=[I(5)],s=[sqrt5];for(let n=1;n<=N;n++){h.push(sc(S(S(h[n-1],n===1?q1:q0),sum(Array.from({length:n-1},(_,j)=>M(h[j+1],h[n-j-1])))),1,5));s.push(M(inv(sc(sqrt5,2)),S(h[n],sum(Array.from({length:n-1},(_,j)=>M(s[j+1],s[n-j-1]))))));}
const nn=N+1;
const hExtra=sc(S(h[nn-1],sum(Array.from({length:nn-1},(_,j)=>M(h[j+1],h[nn-j-1])))),1,5);
const hprime=h.slice(1).concat([hExtra]).map((x,j)=>sc(x,j+1)),ih1=recip(sub(h,c(1))), discH=sub(sub(mul(h,h),h),c(4)), iDiscH=recip(discH);
const B01=scale(recip(add(dd,c(4))),-1,2), B10=scale(dd,1,2), B20=scale(mul(mul(dd,hprime),ih1),1,2), B21=scale(mul(mul(mul(mul(h,sub(c(9),h)),hprime),ih1),iDiscH),1,2);
function v(a,b,c){return [a,b,c]}
function conv(Y,n){let r=[q0,q0,q0];for(let j=1;j<=n;j++){const y=Y[n-j];r[0]=A(r[0],M(B01[j],y[1]));r[1]=A(r[1],M(B10[j],y[0]));r[2]=A(r[2],A(M(B20[j],y[0]),M(B21[j],y[1])));}return r;}
function solve(y,n){const r=y.map(x=>sc(x,1,n));const z=sc(y[1],1,8*n*n);r[0]=S(r[0],z);r[2]=A(r[2],z);return r;}
const pv=[v(Lg,I(4),S(sc(Lg,-1),sc(Theta,2)))],qv=[v(I(-1,2),q0,I(1,2))];for(let n=1;n<=N;n++){qv.push(solve(conv(qv,n),n));pv.push(solve(conv(pv,n).map((x,i)=>S(x,qv[n][i])),n));}
const O=mul(scale(sub(s,c(1)),2).map(x=>M(x,P)),recip(add(s,c(1))));
function physical(y){let Y=[0,1,2].map(i=>y.map(x=>x[i]));let r=add(Y[1],mul(sub(sub(h,scale(dd,2)),c(4)),Y[0]));return mul(s,add(r,mul(scale(ih1,4),Y[2])));}
const EG=physical(pv),EH=physical(qv),FG=sub(EG,O);
const pol=add(add(mul(dd,dd),scale(dd,6)),c(25)),polI=recip(pol),w=scale(mul(add(dd,c(5)),mul(polI,mul(polI,polI))),8192).map(x=>M(x,inv(sqrtP)));
const mG=mul(w,FG),mH=mul(w,EH);let accum=q0;
for(let n=0;n<=N;n++)accum=A(accum,S(sc(mG[n],1,2*n+1),sc(mH[n],2,(2*n+1)**2)));
const NN=BigInt(2*N+3),tail=ceil(D*(14100n*NN+700n),(2n**BigInt(N))*NN*NN);
const E=[accum[0]-tail,accum[1]+tail];function show(a){let s=(a<0n?-a:a).toString().padStart(66,"0");return (a<0n?"-":"")+s.slice(0,-65)+"."+s.slice(-65);}
return {N,proofBound:show(tail),weightedSlice:E.map(show),polynomialIntegral:accum.map(show), F0:FG[0].map(show),H1:EH[1].map(show)};
}
console.log(JSON.stringify(axialSlice(process.argv[2] ? +process.argv[2] : 128)));
