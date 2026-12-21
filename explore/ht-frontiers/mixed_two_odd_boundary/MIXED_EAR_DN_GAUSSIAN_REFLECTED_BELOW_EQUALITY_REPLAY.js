// Exact rational lower bounds on the retained Gaussian primitive bracket.
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
function Q(a,b=1n){a=BigInt(a);b=BigInt(b);const g=gcd(a,b)*(b<0n?-1n:1n);return [a/g,b/g]}
const A=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),V=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),N=a=>Q(-a[0],a[1]),S=(a,b)=>A(a,N(b)); const o=Q(1),z=Q(0),h=Q(1,2);
const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,j)=>A(a[j]||z,b[j]||z));
const scale=(a,k)=>a.map(v=>M(v,k));const mul=(a,b)=>{let c=Array.from({length:a.length+b.length-1},()=>z); for(let j=0;j<a.length;j++)for(let k=0;k<b.length;k++)c[j+k]=A(c[j+k],M(a[j],b[k]));return c;};
function pow(a,n){let r=[o];for(let k=0;k<n;k++)r=mul(r,a);return r;}
function ev(p,x){return p.reduceRight((v,c)=>A(c,M(v,x)),z);}
function int(p,l,u){let F=[z,...p.map((q,j)=>M(q,Q(1,j+1)))];return S(ev(F,u),ev(F,l));}
const b=Q(57,100),fl=pow([S(o,M(b,h)),b],3), fh=A(o,M(b,h));
function pos(w,minus){let k=minus?A(o,w):S(o,w),mu=[o,N(k)];
 let p=add(add(mu,scale(pow(mu,3),Q(-1,3))),add(scale(pow(mu,5),Q(1,10)),scale(pow(mu,7),Q(-1,42))));
 return A(int(mul(p,fl),z,h),int(p,h,minus?V(o,k):o));}
function negUpper(w,rootHi,sLo){if(S(M(rootHi,rootHi),w)[0]<=0n)throw Error('sqrt upper'); const q=V(w,A(o,w));
 const pp=pow([fh,N(M(b,q))],3);const cf=k=>pp.map((v,j)=>M(v,Q(2,(2*(j+k)+1)*(2*(j+k)+3)))).reduce(A,z); const c0=cf(0),c1=cf(1); if(S(A(o,w),M(sLo,sLo))[0]<=0n||S(c0,c1)[0]<=0n)throw Error('chord lower sqrt');const c=A(c1,V(S(c0,c1),sLo));
 if(c[0]<=0n)throw Error('negative cap coefficient');
 return M(M(w,rootHi),c);}
const bands=[[z,Q(7,20),Q(3,5),Q(116,100)],[Q(7,20),Q(2,5),Q(633,1000),Q(118,100)],[Q(2,5),Q(9,20),Q(671,1000),Q(120,100)],[Q(9,20),Q(23,50),Q(679,1000),Q(120,100)],[Q(23,50),Q(47,100),Q(68557,100000),Q(121243,100000)]];
for(const [l,u,r,s] of bands){
 let p=S(pos(u,true),negUpper(u,r,s)),q=A(M(V(S(o,u),A(o,u)),pos(l,false)),p[0]<0n?p:z);
 console.log(q.map(String).join('/'),Number(q[0])/Number(q[1]));
 if(q[0]<=0n)throw Error('strict primitive bracket failed');
}
