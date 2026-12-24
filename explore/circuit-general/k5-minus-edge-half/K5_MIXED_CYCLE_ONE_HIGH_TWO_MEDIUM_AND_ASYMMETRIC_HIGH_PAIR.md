# Complete one-high bins and sparse asymmetric two-high transport

This closes the partition of the one-high spherical exponent bins with a new certified lower, and gives a small further two-high replacement. The total gain is strictly positive but below 0.1; the evidence points to endpoint shape uncertainty under the tilted law rather than omitted one-high categories as the next limitation. The complete upper is unchanged.

## Finish the one-high partition

Use \(z_0,z_1,z_2\) for the spherical moving variables, \(c_n^{(b)}=(b/2)_n/n!\), and call exponents at least 11 high. Earlier disjoint families covered the degree-ten cube, and all patterns with exactly one high exponent and at least one other exponent \(\le1\). The only remaining exactly-one-high patterns have both other exponents between 2 and 10 inclusive.

For each choice of high \(i\), tilt by \(z_i^{11} z_j^2 z_k^2\). For both moderate edges the remaining factor is \(R_8^{(b)}(z)=\sum_{l=0}^8 c_{l+2}^{(b)}z^l\). Exact integer Bernstein conversion of \(R_8R_8''-(R_8')^2\) gives all fifteen coefficients strictly positive, for \(b=1,2\). The proof uses the same power-to-Bernstein transformation and binomial coefficient clearing as the previous shifted degree-seven result. Thus increasing positive log-convex \(R_8\) factors can be coupled with the high-edge resolvent \(1/(1-q_i z_i)\) by joint Jensen. Only four correlated moments of the positive tilt are required: its mass and one first moment in each edge variable. The actually used exponent patterns are \((11,2,2),(12,2,2),(11,3,2),(11,2,3)\), with permutations; no dense degree cube is enlarged.

The directed checker k5_mixed_cycle_one_high_two_medium_lower.cjs uses \(K=1536\), 207,837 contractions, about five seconds. The new disjoint spherical \(S\) is at least \(0.0000078124472246723141111059089903643837\), physical gain at least \(0.0111365807628577336930842762768706933787\). In conjunction with the previous bins, this accounts for **all exactly-one-high exponent patterns** by positive lower bounds; it does not claim to sum their exact values.

## Less fragile asymmetric tilt for two high edges

For a pair of high edges \(i,j\), choose \(i\) of doubled weight two (always possible). Include the third edge \(k\) through degree one and tilt by \(z_i^{11} z_j^5 P_1^{(b_k)}(z_k)\). After resumming the geometric high surrogates, the remaining kernel is
\[
 \frac{c_{11}^{(b_j)}}{1-z_i}\frac{z_j^6}{1-q_j z_j}.
\]
This is jointly **convex**, although it need not be jointly log-convex. The function \(\sqrt{z_j^6/(1-q_jz_j)}=z_j^3(1-q_jz_j)^{-1/2}\) is positive increasing convex (product of two nonnegative increasing convex factors), and the quadratic perspective \((u,v)\mapsto v^2/u\) is convex for \(u>0\) and nondecreasing in \(v\ge0\). Compose with affine \(u=1-z_i\). Joint Jensen is therefore legitimate with just the positive tilted mass and the two correlated first moments, avoiding fragile double-degree-11 subtraction in the weakly tilted edge. This proof works for any residual power \(11-k_0\ge2\), with \(k_0=5\) fixed for the benchmark.

The angular contraction is sparse even with the third exponent up to one. Conditional on the common central transverse direction, the two leaf cosines are independent; their mutual dot has conditional mean equal to the product of the two cosines. Expand the low-neighbor factor into its constant, two planar-coordinate products, and its transverse-dot term. The first three terms use even leaf cosine powers independently. The transverse-dot term uses odd powers at both leaves and inserts one extra factor of the leaf cosine and residual radius at each leaf. Thus each leaf can first be contracted into a polynomial of the central site and the two polynomials paired afterward. No independence assumption about the full edge variables is used.

The directed checker k5_mixed_cycle_asymmetric_two_high_sparse_lower.cjs at \(K=1024\) makes 271,026 central contractions in roughly three seconds. Physical lower contributions for the three pair sectors (third exponent at most one) are respectively at least \(0.0005329374,0.0001028894,0.0001466531\). The first sector contains the previously counted selected pair with third exponent zero, whose lower \(0.0004822884\) is **replaced**, not added. The other two sectors are disjoint and new. The net improvement over that old two-high contribution is at least \(0.0003001916494234079455028389676483519249\).

## Combined status and limiting loss

Taking both certified improvements once gives directed lower \(19.6461898383915323299655018077420232839522\) (see replay endpoints), hence safely
\[
 \boxed{19.64618<P+Q<25.90685.}
\]
The two standalone checkers each use the previously audited endpoint constants and report their separate increments; the last displayed full lower is their exact addition above existing \(19.6347530659792511883269146924975042386486\). The combined gain is over \(0.0114\), not \(0.1\). In the weakly tilted two-high variable, the certified conditional mean is only 0.70--0.75, and its *sixth power* under joint Jensen strongly discounts an endpoint tail. Thus improving this route substantially requires a genuine conditional-law estimate or endpoint concentration information beyond these low correlated moments, not blindly increasing the dense moving-degree cube. Two-high sectors with third exponent \(\ge2\), and the all-three-high sector, are not counted here.

## Exact directed replays

### k5_mixed_cycle_one_high_two_medium_lower.cjs

```javascript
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




function certLog(b,shift){
 const coef=Array.from({length:11-shift},(_,i)=>{const k=i+shift;return b===2?1n:BigInt(bin(2*k,k))*4n**BigInt(10-k);});
 const deriv=a=>a.slice(1).map((x,j)=>x*BigInt(j+1));
 const prod=(a,b)=>{const c=Array(a.length+b.length-1).fill(0n);a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]+=x*y));return c;};
 const p=prod(coef,deriv(deriv(coef))),q0=prod(deriv(coef),deriv(coef)),n=p.length-1;
 let denom=1n;for(let k=0;k<=n;k++)denom*=BigInt(bin(n,k));
 for(let j=0;j<=n;j++){
  let c=0n;for(let k=0;k<=j;k++)c+=(p[k]-q0[k])*BigInt(bin(j,k))*(denom/BigInt(bin(n,k)));
  if(c<=0n)throw Error("log-convex Bernstein coefficient not strictly positive");
 }
 return n+1;
}
const cert=[];for(const b of [1,2])for(const J of [0,2])cert.push(certLog(b,J));

let cnt=0,rows=[];
const bs=[2,2,1];
function moment(i,ns){
 const L=ns.map(n=>edge(2,n,n));
 let part=Z;
 for(let p=0;p<2;p++)for(const a of L[0][p])for(const b of L[1][p])for(const c of L[2][p]){
  const X=U[0].f(a.x+b.x,a.y+b.y,(a.k+b.k)/2),Y=U[1].f(a.x+c.x,a.y+c.y,(a.k+c.k)/2),W=U[2].f(b.x+c.x,b.y+c.y,(b.k+c.k)/2);
  part=A(part,M(M(M(M(a.v,b.v),c.v),theta(a.k,b.k,c.k)),M(M(X,Y),W)));cnt++;
 }
 return part;
}
function coeff(b,k){let y=O;for(let n=1;n<=k;n++)y=q(y,b+2*n-2,2*n);return y;}
function shifted(b,x){let term=coeff(b,2),out=term;for(let n=3;n<=10;n++){term=q(M(term,x),b+2*n-2,2*n);out=A(out,term);}return out;}
const FZ=q(M(M(U[0].mass,U[1].mass),U[2].mass),1,256);
let extra=0n;
for(let i=0;i<3;i++){
 const b=[2,2,2];b[i]=11;
 const m=moment(i,b),z=b.map((_,j)=>moment(i,b.map((t,n)=>t+(n===j?1:0))));
 const r=i===2?I(23,24):O,d0=S(m,M(r,z[i]));
 if(m[0]<=0n||d0[1]<=0n)throw Error("invalid positive moments");
 let lower=M(M([m[0],m[0]],[m[0],m[0]]),inv([d0[1],d0[1]]));
 for(let j=0;j<3;j++)if(j!==i){
  const x=M([z[j][0],z[j][0]],inv([m[1],m[1]]));
  if(x[0]<=0n||x[0]>=D)throw Error('biased edge moment failed');
  lower=M(lower,shifted(bs[j],[x[0],x[0]]));
 }
 const F=M(M(FZ,coeff(bs[i],11)),lower);extra+=F[0];rows.push(F);
}
const show=a=>{let b=(a<0n?-a:a).toString().padStart(41,"0");return (a<0n?"-":"")+b.slice(0,-40)+"."+b.slice(-40);};
const a=sqrt(pi), physical=q(M(a,pi),256), base=q(M(a,A(O,q(M(pi,pi),1,6))),4);

const prev=I(5407334605964223594381781434996288734n+466073678313256258665068559984629696n+114503483319287710481018924043808140n+200663890304597268357671096826329389n+3383311987158021629894942806732278n,10n**40n);

const now=A(base,M(physical,A(prev,[extra,extra])));
return {K,cnt,cert,extraS:show(extra),physicalGain:show(M(physical,[extra,extra])[0]),globalLower:show(now[0]),rows:rows.map(t=>show(t[0]))};
}
const K=process.argv[2]?+process.argv[2]:1536;
console.log(JSON.stringify(improvement(K,1)));
```

### k5_mixed_cycle_asymmetric_two_high_sparse_lower.cjs

```javascript
function highPair(K=1024,k0=5){
const N=17,D=10n**40n;function fl(a,b){if(b<0n)return fl(-a,-b);const q=a/b;return a<0n&&a%b?q-1n:q;}const ce=(a,b)=>-fl(-a,b),I=(a,b=1)=>[fl(BigInt(a)*D,BigInt(b)),ce(BigInt(a)*D,BigInt(b))],Z=I(0),O=I(1);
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
const bs=[2,2,1], endpoints=[[0,1],[0,2],[1,2]];
const FZ=q(M(M(U[0].mass,U[1].mass),U[2].mass),1,256);
const E=new Map(),EL=(n,p)=>{const z=n+','+p;if(!E.has(z))E.set(z,edge(2,n,n)[p]);return E.get(z);};
function moment(i,j,ni,nj,last){
 const k=3-i-j,shared=endpoints[i].filter(x=>endpoints[j].includes(x))[0];
 const left=endpoints[i].filter(x=>x!==shared)[0], right=endpoints[j].filter(x=>x!==shared)[0];
 let out=Z;
 for(const [dx,dy,dt,cf] of [[0,0,0,last?I(4+bs[k],4):O],...(last?[[1,0,0,I(bs[k],4)],[0,1,0,I(bs[k],4)],[0,0,1,I(bs[k],4)]]:[])]){
  const compress=(n,far)=>{
   const out=new Map();
   for(const e of EL(n,dt)){
    const z=(e.k-dt)/2,val=M(M(e.v,U[far].f(e.x+dx,e.y+dy,z+dt)),theta(e.k+dt,0,0));
    const key=(e.x*32+e.y)*32+z,old=out.get(key);
    out.set(key,{x:e.x,y:e.y,z,v:A(old?old.v:Z,val)});
   }
   return [...out.values()];
  };
  const T=compress(ni,left),V=compress(nj,right);
  let part=Z;
  for(const a of T)for(const b of V){
   part=A(part,M(M(a.v,b.v),U[shared].f(a.x+b.x,a.y+b.y,a.z+b.z+dt)));cnt++;
  }
  out=A(out,M(cf,part));
 }
 return out;
}
const pow=(a,n)=>{let x=O;for(let j=0;j<n;j++)x=M(x,a);return x;};
function calc(i,j){
 const m=moment(i,j,11,k0,true), p=moment(i,j,12,k0,true), h=moment(i,j,11,k0+1,true), rj=j===2?I(23,24):O;
 const dx=S(m,p);
 if(m[0]<=0n||dx[1]<=0n||h[0]<=0n)throw Error("positive joint moment required");
 const y=M([h[0],h[0]],inv([m[1],m[1]]));if(y[0]>=D)throw Error("tilted lower mean");
 const yy=[y[0],y[0]];
 let cof=O;if(j===2)for(let n=1;n<=11;n++)cof=q(cof,2*n-1,2*n);
 const L=[m[0],m[0]], v=M(M(M(L,L),inv([dx[1],dx[1]])),M(pow(yy,11-k0),inv(S(O,M(rj,yy)))));
 return {lower:M(M(FZ,cof),v)[0],moments:[m,p,h],y:yy};
}
const show=a=>{let b=(a<0n?-a:a).toString().padStart(41,"0");return (a<0n?"-":"")+b.slice(0,-40)+"."+b.slice(-40);};
const rows=[[0,1],[0,2],[1,2]].map(([i,j])=>calc(i,j));
const sqrtPi=sqrt(pi),physical=q(M(sqrtPi,pi),256),base=q(M(sqrtPi,A(O,q(M(pi,pi),1,6))),4);
const highOld=3383311987158021629894942806732278n;
const sum=(rows[0].lower>highOld?rows[0].lower:highOld)+rows[1].lower+rows[2].lower;
const earlier=I(5407334605964223594381781434996288734n+466073678313256258665068559984629696n+114503483319287710481018924043808140n+200663890304597268357671096826329389n,10n**40n);
const full=A(base,M(physical,A(earlier,[sum,sum])))[0];
return {K,k0,cnt,rows:rows.map(x=>({S:show(x.lower),physical:show(M(physical,[x.lower,x.lower])[0]),mean:x.y.map(show),moments:x.moments.map(t=>t.map(show))})),newGain:show(M(physical,[sum-highOld,sum-highOld])[0]),globalLower:show(full)};
}
const K=process.argv[2]?+process.argv[2]:1024;
if(K>2048)throw Error("bounded work only");
console.log(JSON.stringify(highPair(K)));
```
