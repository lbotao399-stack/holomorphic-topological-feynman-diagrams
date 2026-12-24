function compactPrototype(N=12, NS=32, NW=32){
const D=10n**25n;function f(a,b){if(b<0n)return f(-a,-b);let q=a/b;return a<0n&&a%b?q-1n:q}const c=(a,b)=>-f(-a,b),I=(a,b=1)=>[f(BigInt(a)*D,BigInt(b)),c(BigInt(a)*D,BigInt(b))],Z=I(0),O=I(1),A=(a,b)=>[a[0]+b[0],a[1]+b[1]],S=(a,b)=>[a[0]-b[1],a[1]-b[0]];
function M(a,b){if(a[0]>=0n&&b[0]>=0n)return [f(a[0]*b[0],D),c(a[1]*b[1],D)];const x=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]].sort((u,v)=>u<v?-1:u>v?1:0);return [f(x[0],D),c(x[3],D)];}
const abs=a=>a<0n?-a:a,max=(x,y)=>x>y?x:y,min=(x,y)=>x<y?x:y, q=(a,n,d=1)=>M(a,I(n,d));
function sq(x){const l=abs(x[0]),h=abs(x[1]),aa=x[0]<=0n&&x[1]>=0n?0n:min(l,h),bb=max(l,h);return [f(aa*aa,D),c(bb*bb,D)];}
function inv(a){if(a[0]<=0n)throw Error("nonpositive");return [f(D*D,a[1]),c(D*D,a[0])];}
function rt(n){if(n<2n)return n;let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let b=(a+n/a)>>1n;if(b>=a)return a;a=b;}}
function sqrt(a){if(a[0]<0n)throw Error("sqrt");return [rt(a[0]*D), rt(a[1]*D)+1n];}
function atan(m){let a=Z,u=BigInt(m);for(let j=0;j<32;j++){a=A(a,I(j%2?-1:1,BigInt(2*j+1)*u));u*=BigInt(m*m);}let H=c(D,65n*u);return [a[0]-H,a[1]+H];}
const pi=S(q(atan(5),16),q(atan(239),4)),pref=q(inv(sqrt(pi)),8);
const TB=Array.from({length:NS},(_,i)=>[I(i,NS)[0],I(i+1,NS)[1]]), WB=Array.from({length:NW},(_,i)=>[I(i,NW)[0],I(i+1,NW)[1]]);
function mass(i,n){let k=BigInt(i),u=k+1n,N=BigInt(NS),m=BigInt(n);return S(I(u**(m+1n)-k**(m+1n),(m+1n)*N**(m+1n)),I(u**(m+2n)-k**(m+2n),(m+2n)*N**(m+2n)));}
const ms0=TB.map((_,i)=>mass(i,3)),ms1=TB.map((_,i)=>mass(i,1));
function aw(i){const x=I(i,NW),y=S(O,sq(x));y[0]=max(0n,y[0]);y[1]=max(0n,y[1]);return M(y,sqrt(y));}
const mw=WB.map((_,i)=>q(S(aw(i),aw(i+1)),8,3));
function quad(T,x,u){const p=S(O,T),r=M(x,T),s=A(sq(p),sq(r));let U=S(s,q(M(M(p,r),u),2));const L=M(S(O,[0n,max(abs(u[0]),abs(u[1]))]),s);U[0]=max(U[0],L[0]);return U;}
const XV=Array.from({length:N},(_,i)=>[I(N+2*i,4*N)[0],I(N+2*i+2,4*N)[1]]), UV=Array.from({length:N},(_,i)=>[I(-3*N+6*i,4*N)[0],I(-3*N+6*i+6,4*N)[1]]);
const k2=UV.map(u=>S(O,sq(u))),ks=k2.map(sqrt);let T0=Z,T1=Z;
for(const x of XV){const y=S(O,x),xy=M(x,y),x2=sq(x),y2=sq(y);
 const uScale=UV.map(u=>TB.map(t=>inv(quad(t,x,u)))),vScale=UV.map(v=>TB.map(t=>inv(quad(t,y,v))));
 for(let i=0;i<N;i++)for(let j=0;j<N;j++){
  let I0=Z,I1=Z;
  for(let k=0;k<NS;k++){const s=M(uScale[i][k],vScale[j][k]);I1=A(I1,M(ms1[k],s));I0=A(I0,M(ms0[k],M(s,vScale[j][k])));}
  const aa=A(sq(S(q(x,2),O)),M(xy,A(sq(S(UV[i],UV[j])),sq(S(ks[i],ks[j]))))),b=q(M(xy,M(ks[i],ks[j])),4);let F=Z;
  for(let k=0;k<NW;k++){
    const [l,h]=WB[k], r=sqrt(A(aa,M(b,sq([l,h]))));
    const lo=l===0n?0n:M([l,l],inv(sqrt(A([aa[1],aa[1]],M([b[1],b[1]],sq([l,l]))))))[0];
    const hi=M([h,h],inv(sqrt(A([aa[0],aa[0]],M([b[0],b[0]],sq([h,h]))))))[1];
    F=A(F,M(mw[k],M([lo,hi],inv(A(O,r)))));
  }
  const fac=M(x2,M(k2[i],k2[j]));T0=A(T0,M(M(fac,y2),M(I0,F)));T1=A(T1,M(fac,M(I1,F)));
 }}
const V=q(pref,9,8*N**3),j0=M(V,T0),j1=M(V,T1);const show=x=>{let s=x.toString().padStart(26,"0");return s.slice(0,-25)+"."+s.slice(-25);};
return {N,NS,NW,j0:j0.map(show),j1:j1.map(show),total:A(j0,j1).map(show)};
}
const n=process.argv[2]?+process.argv[2]:20, ns=process.argv[3]?+process.argv[3]:48, nw=process.argv[4]?+process.argv[4]:48;
console.log(JSON.stringify(compactPrototype(n,ns,nw)));
