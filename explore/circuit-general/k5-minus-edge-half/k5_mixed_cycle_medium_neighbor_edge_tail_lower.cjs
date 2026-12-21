function improvement(K=1024,J=1){
const N=15,D=10n**40n;function fl(a,b){if(b<0n)return fl(-a,-b);const q=a/b;return a<0n&&a%b?q-1n:q;}const ce=(a,b)=>-fl(-a,b),I=(a,b=1)=>[fl(BigInt(a)*D,BigInt(b)),ce(BigInt(a)*D,BigInt(b))],Z=I(0),O=I(1);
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



let cnt=0, raw=[];
function one(idx,k,jdx=-1){
 const L=[2,2,1].map((b,i)=>i===idx?edge(2,k,k):i===jdx?edge(b,2,2):edge(b,0,1));
 let part=Z;
 for(let p=0;p<2;p++)for(const a of L[0][p])for(const b of L[1][p])for(const c of L[2][p]){
  const X=U[0].f(a.x+b.x,a.y+b.y,(a.k+b.k)/2),Y=U[1].f(a.x+c.x,a.y+c.y,(a.k+c.k)/2),W=U[2].f(b.x+c.x,b.y+c.y,(b.k+c.k)/2);
  part=A(part,M(M(M(M(a.v,b.v),c.v),theta(a.k,b.k,c.k)),M(M(X,Y),W)));cnt++;
 }
 return part;
}
const FZ=q(M(M(U[0].mass,U[1].mass),U[2].mass),1,256);
let extra=0n;
for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j){
 const r=i===2?I(23,24):O, m0=one(i,11,j),m1=one(i,12,j),d0=S(m0,M(r,m1));
 if(m0[0]<=0n||d0[1]<=0n)throw Error("invalid positive moments");
 let coef=O;if(i===2)for(let n=1;n<=11;n++)coef=q(coef,2*n-1,2*n);
 const jensen=M(M([m0[0],m0[0]],[m0[0],m0[0]]),inv([d0[1],d0[1]])),scale=M(FZ,coef);
 const val=M(scale,jensen);extra+=val[0];raw.push(val);
}
const show=a=>{let b=(a<0n?-a:a).toString().padStart(41,"0");return (a<0n?"-":"")+b.slice(0,-40)+"."+b.slice(-40);};
const a=sqrt(pi), physical=q(M(a,pi),256), base=q(M(a,A(O,q(M(pi,pi),1,6))),4);
const oldCube=5407334605964223594381781434996288734n;
const oldTail=466073678313256258665068559984629696n;
const highPair=161937548349857190072346253755649n;
const prev=I(oldCube+oldTail+highPair,10n**40n), now=A(base,M(physical,A(prev,[extra,extra])));
return {K,cnt,additionalS:show(extra),physicalGain:show(M(physical,[extra,extra])[0]),globalLower:show(now[0]),eachTailLower:raw.map(t=>show(t[0]))};
}
const K=process.argv[2]?+process.argv[2]:1536;
if(K>2048)throw Error("bounded correction benchmark");
console.log(JSON.stringify(improvement(K,1)));
