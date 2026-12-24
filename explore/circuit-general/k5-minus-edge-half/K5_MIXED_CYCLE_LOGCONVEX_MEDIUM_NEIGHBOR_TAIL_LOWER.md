# Log-convex truncated tails give a stronger disjoint full lower

This exploits a finite log-convexity theorem for the truncated binomial kernel, rather than escalating the complete degree cube. The new \(S\)-families are disjoint from every previous addend and raise the certified full lower to \(19.63475\).

## Finite log-convexity, exactly checked

For doubled edge weight \(b=1,2\) let \(c_n^{(b)}=(b/2)_n/n!\). Define
\[
 P_{10}^{(b)}(z)=\sum_{n=0}^{10}c_n^{(b)}z^n,\qquad
 R_7^{(b)}(z)=\sum_{j=0}^7 c_{j+3}^{(b)} z^j .
\]
Both polynomials are positive, increasing, and strictly log-convex on \([0,1]\). The nontrivial part is finite: for each polynomial \(P\), compute \(P P''-(P')^2\) and change from powers to the Bernstein basis of its actual degree \(m=2\deg P-2\). The coefficient at index \(j\) is \(\sum_{k\le j} a_k\binom jk/\binom m k\) if the power coefficients are \(a_k\). Scaling all coefficients of \(P\) to integers is exact: for \(b=1\) use \(4^{10}\) and \(c_n=\binom{2n}n/4^n\); for \(b=2\) all \(c_n=1\). The checker verifies that all Bernstein coefficients have strictly positive integer numerators after multiplying by the common positive product of denominators. There are 19 coefficients for each \(P_{10}\) and 13 for each \(R_7\). This establishes the sign throughout the interval, not just at sampled points. The analogous statement is not assumed for arbitrary truncation/shift.

## Disjoint stratum and coupled Jensen comparison

The new six ordered strata use exactly one moving-edge exponent \(n_i\ge11\), a second exponent \(3\le n_j\le10\), and the remaining exponent \(n_k\le1\). They do not overlap:
* the old all-exponents-at-most-ten cube;
* the old exactly-one-high/other-two-at-most-one tails;
* the old exactly-one-high with one neighbor exponent exactly two and the other at most one;
* the selected two-high/third-zero sector.

For one of the new strata, tilt the normalized independent site measure by \(z_i^{11}z_j^3P_1^{(b_k)}(z_k)\). Let \(m\) be its unnormalized mass, \(u_i,u_j\) its unnormalized first moments of \(z_i,z_j\). The true high factor is exact geometric when \(b_i=2\), and for \(b_i=1\) it is bounded below by the previous geometric factor with ratio \(q_i=23/24\); use \(q_i=1\) for weight two. The medium range is exactly \(z_j^3 R_7^{(b_j)}(z_j)\). Since
\((1-q_i z_i)^{-1}R_7^{(b_j)}(z_j)\) is jointly log-convex and positive on the relevant domain, joint Jensen gives the lower for the entire family
\[
 c_{11}^{(b_i)}\, \frac{m^2}{m-q_i u_i}\,
 R_7^{(b_j)}\!\left(\frac{u_j}{m}\right).
\]
Both tilted first moments are computed under the **same correlated three-site measure**, not factored as independent edge means. Monotonicity of \(R_7\) allows its directed evaluation at the lower ratio \(u_j^{\rm lo}/m^{\rm hi}\). The denominator uses a positive upper endpoint and the numerator a positive lower endpoint. All six families require just three moments each; only exponents \(11,12\) and \(3,4\) appear in their high and medium tilts, not a high-degree dense moving-edge cube. The same log-convexity theorem would allow a single joint comparison on the entire exactly-one-high stratum with \(P_{10}\) factors, but that would overlap previous counted strata and has not been added.

## Directed result

At site-series cutoff \(K=1536\), 214,704 finite directed angular/site contractions give a new additional spherical contribution
\[
 S_{\rm extra}\ge0.0000200663890304597268357671096826329389,
\]
equivalent to physical gain \(0.0286044763734081451195609748940132556131\). Add it exactly once to the earlier recorded disjoint cube, one-high low/mid-two tails, and the improved selected two-high contribution. The resulting directed lower is \(19.6347530659792511883269146924975042386486\), giving
\[
 \boxed{19.63475<P+Q<25.90685.}
\]
The dependency-free Node BigInt checker below replays this positive increment and finite Bernstein certificates in about five seconds in hosted V8. The prior verified disjoint endpoints are input constants; the checker does not rerun the old degree-ten cube or upper calculation. No numerical claim on the exact value is made.

## Directed exact replay

```javascript
function improvement(K=1024,J=1){
const N=16,D=10n**40n;function fl(a,b){if(b<0n)return fl(-a,-b);const q=a/b;return a<0n&&a%b?q-1n:q;}const ce=(a,b)=>-fl(-a,b),I=(a,b=1)=>[fl(BigInt(a)*D,BigInt(b)),ce(BigInt(a)*D,BigInt(b))],Z=I(0),O=I(1);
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
const cert=[];for(const b of [1,2])for(const J of [0,3])cert.push(certLog(b,J));
let cnt=0,rows=[];
const bs=[2,2,1];
function moment(i,j,hi,med){
 const L=[0,1,2].map(l=>l===i?edge(2,hi,hi):l===j?edge(2,med,med):edge(bs[l],0,1));
 let part=Z;
 for(let p=0;p<2;p++)for(const a of L[0][p])for(const b of L[1][p])for(const c of L[2][p]){
  const X=U[0].f(a.x+b.x,a.y+b.y,(a.k+b.k)/2),Y=U[1].f(a.x+c.x,a.y+c.y,(a.k+c.k)/2),W=U[2].f(b.x+c.x,b.y+c.y,(b.k+c.k)/2);
  part=A(part,M(M(M(M(a.v,b.v),c.v),theta(a.k,b.k,c.k)),M(M(X,Y),W)));cnt++;
 }
 return part;
}
function coeff(b,k){let y=O;for(let n=1;n<=k;n++)y=q(y,b+2*n-2,2*n);return y;}
function shifted(b,x){let term=coeff(b,3),out=term;for(let n=4;n<=10;n++){term=q(M(term,x),b+2*n-2,2*n);out=A(out,term);}return out;}
const FZ=q(M(M(U[0].mass,U[1].mass),U[2].mass),1,256);
let extra=0n;
for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j){
 const r=i===2?I(23,24):O, m=moment(i,j,11,3), v=moment(i,j,12,3), z=moment(i,j,11,4), d0=S(m,M(r,v));
 if(m[0]<=0n||d0[1]<=0n)throw Error("invalid positive moments");
 const x=M([z[0],z[0]],inv([m[1],m[1]]));
 if(x[0]<=0n||x[0]>=D)throw Error('biased edge moment failed');
 const lower=M(M(M([m[0],m[0]],[m[0],m[0]]),inv([d0[1],d0[1]])),shifted(bs[j],[x[0],x[0]]));
 const F=M(M(FZ,coeff(bs[i],11)),lower);extra+=F[0];rows.push(F);
}
const show=a=>{let b=(a<0n?-a:a).toString().padStart(41,"0");return (a<0n?"-":"")+b.slice(0,-40)+"."+b.slice(-40);};
const a=sqrt(pi), physical=q(M(a,pi),256), base=q(M(a,A(O,q(M(pi,pi),1,6))),4);
const prev=I(5407334605964223594381781434996288734n+3383311987158021629894942806732278n+466073678313256258665068559984629696n+114503483319287710481018924043808140n,10n**40n);
const now=A(base,M(physical,A(prev,[extra,extra])));
return {K,cnt,cert,extraS:show(extra),physicalGain:show(M(physical,[extra,extra])[0]),globalLower:show(now[0]),rows:rows.map(t=>show(t[0]))};
}
const K=process.argv[2]?+process.argv[2]:1536;
console.log(JSON.stringify(improvement(K,1)));
```
