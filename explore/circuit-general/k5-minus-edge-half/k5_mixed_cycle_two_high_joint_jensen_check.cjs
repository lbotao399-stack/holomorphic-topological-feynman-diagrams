function highPair(K=1024){
const N=23,D=10n**40n;function fl(a,b){if(b<0n)return fl(-a,-b);const q=a/b;return a<0n&&a%b?q-1n:q;}const ce=(a,b)=>-fl(-a,b),I=(a,b=1)=>[fl(BigInt(a)*D,BigInt(b)),ce(BigInt(a)*D,BigInt(b))],Z=I(0),O=I(1);
const A=(a,b)=>[a[0]+b[0],a[1]+b[1]],S=(a,b)=>[a[0]-b[1],a[1]-b[0]];function M(a,b){let t=a.flatMap(u=>b.map(v=>u*v)).sort((a,b)=>a<b?-1:a>b?1:0);return [fl(t[0],D),ce(t[3],D)];}const q=(a,n,d=1)=>M(a,I(n,d));function inv(a){if(a[0]<=0n)throw Error("inverse");return [fl(D*D,a[1]),ce(D*D,a[0])];}
function isqrt(n){if(n<2n)return n;let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let b=(a+n/a)>>1n;if(b>=a)return a;a=b;}}function sqrt(a){return [isqrt(a[0]*D),isqrt(a[1]*D)+1n]}
function atan(m){let a=Z,u=BigInt(m);for(let i=0;i<48;i++){a=A(a,I(i%2?-1:1,BigInt(2*i+1)*u));u*=BigInt(m*m);}let e=ce(D,97n*u);return [a[0]-e,a[1]+e];}
const pi=S(q(atan(5),16),q(atan(239),4));

function bin(n,k){let v=1;for(let j=1;j<=k;j++)v=v*(n+1-j)/j;return v;}function multin(n,i,j){return bin(n,i)*bin(n-i,j);}
const cs=Array.from({length:N+1},(_,i)=>Array.from({length:i+1},(_,j)=>bin(i,j)*2**j*(-1)**(i-j)));
function site(p,q0){let W=p===3&&q0===1?I(1,2):p===3?I(2,3):I(4,3),mom=Array.from({length:N+1},()=>Array(N+1).fill(Z));
 for(let k=0;k<=K;k++){const a=2*k+5-p,b=2*k+5-q0,sum=a+b,rad=q(W,4,(2*k+1)*(2*k+3)),X=[O];for(let i=0;i<N;i++)X.push(q(X[i],a+2*i,sum+2*i));for(let i=0;i<=N;i++){let x=cs[i].reduce((s,m,j)=>A(s,q(X[j],m)),Z),m=M(rad,x);for(let j=0;j+i<=N;j++)if(2*k>=j)mom[i][j]=A(mom[i][j],m);}W=q(W,4*a*b,sum*(sum+2));}
 const tail=q(W,2,2*K+3)[1], pre=q(inv(pi),1,p+q0===4?1:2);
 for(let i=0;i<=N;i++)for(let j=0;i+j<=N;j++)mom[i][j]=M([mom[i][j][0]-(i%2?tail:0n),mom[i][j][1]+tail],pre);
 const mass=mom[0][0];for(let i=0;i<=N;i++)for(let j=0;i+j<=N;j++)mom[i][j]=M(mom[i][j],inv(mass));
 const tab=new Map();function f(a,b,m){const k=a+","+b+","+m;if(tab.has(k))return tab.get(k);let x=Z;for(let i=0;i<=m;i++)for(let j=0;i+j<=m;j++)x=A(x,q(mom[a+2*i][b+2*j],multin(m,i,j)*(-1)**(i+j)));tab.set(k,x);return x;}
 return {mass,mom,f};
}

const U=[site(3,1),site(3,2),site(1,4)];
function edge(b,L,H){const p=[O],c=Array(H+1).fill(Z),out=[[],[]];for(let n=1;n<=H;n++)p.push(q(p[n-1],b+2*(n-1),2*n));for(let n=0;n<=H;n++)for(let j=Math.max(n,L);j<=H;j++)c[n]=A(c[n],q(p[j],bin(j,n),2**j));for(let n=0;n<=H;n++)for(let x=0;x<=n;x++)for(let y=0;x+y<=n;y++){const k=n-x-y;out[k%2].push({x,y,k,v:q(c[n],multin(n,x,y))});}return out;}
function poch(a,d,n){let x=O;for(let k=0;k<n;k++)x=q(x,a+d*k,d);return x;}
const cache=new Map();function theta(i,j,k){const key=i+','+j+','+k;if(cache.has(key))return cache.get(key);let z=Z;for(let l=0;2*l<=k;l++){const a=(i+k-2*l)/2,b=(j+k-2*l)/2;
const s=r=>M(M(poch(1,2,r),poch(3,2,l)),inv(poch(2,1,r+l)));
z=A(z,q(M(s(a),s(b)),bin(k,2*l),2*l+1));}
cache.set(key,z);return z;}



let cnt=0;
const FZ=q(M(M(U[0].mass,U[1].mass),U[2].mass),1,256);
function one(i,j,k0,k1){
 let part=Z;
 const EL=edge(2,k0,k0)[0], ER=edge(2,k1,k1)[0];
 const cl=3-i-j; // high edges indexed (01),(02),(12), each pair inferred below.
 const shared=(i===0&&j===1)?0:(i===0&&j===2)?1:2;
 const left= i===0?(shared===0?1:0):2;
 const right=j===1?(shared===0?2:0):(shared===1?2:1);
 const compress=(E,far)=>{
  const out=new Map();
  for(const e of E){
   const val=M(M(e.v,U[far].f(e.x,e.y,e.k/2)),theta(e.k,0,0));
   const key=(e.x*32+e.y)*32+e.k/2;
   const old=out.get(key);
   out.set(key,{x:e.x,y:e.y,z:e.k/2,v:A(old?old.v:Z,val)});
  }
  return [...out.values()];
 };
 const T=compress(EL,left), V=compress(ER,right);
 for(const a of T)for(const b of V){
  part=A(part,M(M(a.v,b.v),U[shared].f(a.x+b.x,a.y+b.y,a.z+b.z)));cnt++;
 }
 return part;
}
function calc(i,j){
 const m=one(i,j,11,11), p=one(i,j,12,11), h=one(i,j,11,12), ri=i===2?I(23,24):O, rj=j===2?I(23,24):O;
 const dx=S(m,M(ri,p)),dy=S(m,M(rj,h));
 if(m[0]<=0n||dx[1]<=0n||dy[1]<=0n)throw Error("positive joint moment required");
 let cof=O;if(j===2)for(let n=1;n<=11;n++)cof=q(cof,2*n-1,2*n);
 const L=[m[0],m[0]], v=M(M(M(L,L),L),inv(M([dx[1],dx[1]],[dy[1],dy[1]])));
 return {lower:M(M(FZ,cof),v)[0],moments:[m,p,h],den:[dx,dy]};
}
const show=a=>{let b=(a<0n?-a:a).toString().padStart(41,"0");return (a<0n?"-":"")+b.slice(0,-40)+"."+b.slice(-40);};
const P=calc(0,1), sqrtPi=sqrt(pi), physical=q(M(sqrtPi,pi),256);
const prev=I(5407334605964223594381781434996288734n+466073678313256258665068559984629696n,10n**40n);
const center=q(M(sqrtPi,A(O,q(M(pi,pi),1,6))),4);
const gain=M(physical,[P.lower,P.lower])[0], full=A(center,M(physical,A(prev,[P.lower,P.lower])))[0];
return {K,cnt,extraS:show(P.lower),gain:show(gain),globalLower:show(full),moments:P.moments.map(x=>x.map(show)),den:P.den.map(x=>x.map(show))};
}
const K=process.argv[2]?+process.argv[2]:1024;
if(K<1||K>2048)throw Error("bounded high-pair benchmark");
console.log(JSON.stringify(highPair(K)));
