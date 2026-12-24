
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
const Q=(a,b=1)=>{a=BigInt(a);b=BigInt(b);const g=gcd(a,b);return[a/g,b/g]};
const A=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), M=(a,b)=>Q(a[0]*b[0],a[1]*b[1]);
const D=(a,b)=>A(a,[-b[0],b[1]]);
const DV=(a,b)=>Q(a[0]*b[1],a[1]*b[0]);
const pow=(a,n)=>Q(a[0]**BigInt(n),a[1]**BigInt(n));
const choose=(n,k)=>{let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v;};
const assert=(t,msg)=>{if(!t)throw Error(msg||"exact check failed");};
const evalp=(cs,x)=>cs.reduceRight((v,c)=>A(c,M(x,v)),Q(0));
const zz=Q(5,6);
const csA=[[-60,-144,-72,48,36], [0,-90,100,328,-4,-142].slice(1), [240,336,-312,-240,168],[-448,128,160,-32]].map(c=>evalp(c.slice().reverse().map(x=>Q(x)),zz));
const csB=[[-165,-90,120,42,-3],[120,392,-220,-104,4],[-224,64,80,-16]].map(c=>evalp(c.slice().reverse().map(x=>Q(x)),zz));
const R=[...csA.map((x,i)=>[i,1,x]),...csB.map((x,i)=>[i,0,x])], H=[];
for(const [i,j,c] of R)if(i>0)for(const [dq,sg] of [[0,1],[1,-1]])H.push([i+dq,j,M(c,Q(2*i*sg))]);
for(let i=0;i<csA.length;i++)for(const [dq,j,v] of [[0,0,Q(1,4)],[0,1,Q(-4)],[1,1,Q(3)],[2,2,Q(1)]])H.push([i+dq,j,M(csA[i],v)]);
const cache=new Map;
function means(q){const k=q.join("/");if(cache.has(k))return cache.get(k);
 let den=Q(0),num=Q(0),v=Q(1);
 for(let n=0;n<224;n++){
  const a=Q(2*n+1,2*n+2);
  den=A(den,v); num=A(num,M(a,v)); v=M(v,M(q,M(a,a)));
 }
 const tail=DV(v,D(Q(1),q));
 const out=[DV(num,A(den,tail)),DV(A(num,tail),den)];cache.set(k,out);return out;
}
function U(q){return q[0]===0n?[Q(1,16),Q(1,16)]:means(q).map(m=>DV(D(m,Q(1,2)),q));}
function controls(T,q0,q1,u0,u1){
 const n=Math.max(...T.map(a=>a[0])),m=Math.max(...T.map(a=>a[1])),w=D(q1,q0),v=D(u1,u0);
 let P=Array.from({length:n+1},()=>Array.from({length:m+1},()=>Q(0)));
 for(const [i,j,c] of T)for(let r=0;r<=i;r++)for(let s=0;s<=j;s++){
  const x=[c,Q(choose(i,r)*choose(j,s)),pow(q0,i-r),pow(w,r),pow(u0,j-s),pow(v,s)].reduce(M);
  P[r][s]=A(P[r][s],x);
 }
 const out=[];
 for(let i=0;i<=n;i++)for(let j=0;j<=m;j++){
  let a=Q(0);
  for(let r=0;r<=i;r++)for(let s=0;s<=j;s++)a=A(a,M(P[r][s],M(Q(choose(i,r),choose(n,r)),Q(choose(j,s),choose(m,s)))));
  out.push(a);
 }
 return out;
}
function cover(T,a,b,sign,depth=0){const p=controls(T,a,b,U(a)[0],U(b)[1]); if(p.every(v=>BigInt(sign)*v[0]>0n))return 1;
 assert(depth<8,"unresolved q leaf "+a.join("/")+" "+b.join("/"));const mid=M(A(a,b),Q(1,2));return cover(T,a,mid,sign,depth+1)+cover(T,mid,b,sign,depth+1);}
const ql=Q(17,25),qr=Q(18,25);
console.log("fixed-b origin sign/derivative exact leaf counts",cover(R,Q(0),ql,-1),cover(H,ql,qr,1),cover(R,qr,Q(11,12),1));
function signAt(T,q,sg){
 const us=U(q);assert(us.every(u=>BigInt(sg)*T.reduce((tot,[i,j,c])=>A(tot,M(c,M(pow(q,i),pow(u,j)))),Q(0))[0]>0n),"origin sign");
}
const tfix=t=>DV(M(Q(11,6),t),A(Q(1),t));
const a=tfix(Q(61838494,100000000)),b=tfix(Q(61838496,100000000));
assert(D(a,ql)[0]>0n&&D(qr,b)[0]>0n);
signAt(R,a,-1);signAt(R,b,1);console.log("unique origin at b=6/5 bracket 0.61838494 < t < 0.61838496");
function C(t){
 const q=tfix(t),q2=pow(q,2),z=zz,z2=pow(z,2),z3=pow(z,3),z4=pow(z,4);
 const aa=M(D(Q(1),z),[M(Q(16),q2),M(Q(-12),M(q,z2)),M(Q(-36),M(q,z)),M(Q(-24),q),M(Q(7),pow(A(Q(1),z),3))].reduce(A));
 const bb=[M(Q(-24),M(q2,z3)),M(Q(-40),M(q2,z2)),M(Q(16),M(q2,z)),M(Q(14),M(q,z4)),M(Q(46),M(q,z3)),M(Q(34),M(q,z2)),M(Q(2),M(q,z)),M(Q(-7),z4),M(Q(-20),z3),M(Q(-18),z2),M(Q(-4),z),Q(1)].reduce(A);
 return means(q).map(m=>A(aa,M(bb,m)));
}
assert(C(Q(78696262,100000000)).every(v=>v[0]<0n));
assert(C(Q(78696264,100000000)).every(v=>v[0]>0n));
console.log("finite-part C bracket at b=6/5: 0.78696262 < t < 0.78696264");
