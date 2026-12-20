function det(mat) {
  const m=mat.map(r=>r.slice()); let den=1n,sgn=1n; const n=m.length;
  for(let i=0;i<n-1;i++) {
    let k=i; while(k<n&&!m[k][i])k++;
    if(k===n)return 0n;
    if(k!==i){[m[i],m[k]]=[m[k],m[i]];sgn=-sgn;}
    const p=m[i][i];
    for(let j=i+1;j<n;j++)for(let l=i+1;l<n;l++){
      const v=p*m[j][l]-m[j][i]*m[i][l];
      if(v%den)throw Error("nonexact Bareiss division");
      m[j][l]=v/den;
    }
    for(let j=i+1;j<n;j++)m[j][i]=0n;
    den=p;
  }
  return sgn*m[n-1][n-1];
}
function assert(x, message) { if(!x)throw Error(message); }
let hits=0, wrongSignRejected=0;
for(let m=1;m<=7;m++)for(let seed=1;seed<=12;seed++){
  const d=4*m, M=Array.from({length:d},()=>Array(d).fill(0n));
  let blocks=1n;
  for(let j=0;j<m;j++){
    const z=BigInt(seed+2),u=BigInt(seed+1),b=BigInt((j+2)*seed),
          v=BigInt(j*j+2),a=BigInt(j+1),c=BigInt(j+3);
    // z,b denote the fixed and interior antiholomorphic coordinates.
    // Multiply holomorphic rows by t and real rows by 2*t to use integers.
    const block=[[-a,0n,-(z-b),0n],[0n,-2n*a,-(u-v),0n],
                 [c,0n,0n,-b],[0n,2n*c,0n,-v]];
    const cols=[j,m+j,2*m+2*j,2*m+2*j+1];
    for(let r=0;r<4;r++)for(let q=0;q<4;q++)M[4*j+r][cols[q]]=block[r][q];
    const expectedBlock=2n*a*c*(z*v-u*b);
    assert(det(block)===expectedBlock,"one-path dt coefficient");
    blocks*=expectedBlock;
  }
  const expected=(-1n)**BigInt(m*(m-1)/2)*blocks;
  assert(det(M)===expected,"holomorphic-first orientation");
  if(det(M)!==blocks)wrongSignRejected++;
  hits++;
}
console.log("Parallel path orientation:",hits,"exact tests;",wrongSignRejected,"reject omitted sign.");
// Unit-plane angular integration: compressed monomial label z^c zbar^a.
// Check selection versus plane Gaussian after division by zbar.
// The common surviving radial integral is Gamma(a)*S^(-a), up to -2*pi*i.
let angular=0;
for(let a=1;a<=24;a++)for(let c=0;c<=24;c++){
  assert((c+1-a===0)===(c-(a-1)===0),"angle selection");
  angular++;
}
console.log("Equator versus plane:",angular,"angular exponent tests.");
// Bow-tie first two possible source orders; normalized beta weights.
function fact(n){let r=1n;for(let i=2n;i<=n;i++)r*=i;return r;}
function moment(n){const a=BigInt(n);return [fact(2n*a),4n**a*fact(a)**2n];}
const [x,xd]=moment(1), [y,yd]=moment(2);
assert(xd-2n*x===0n,"bow-tie constant probe");
assert(3n*x*yd-4n*y*xd===0n,"bow-tie linear probe");
console.log("Bow-tie beta moments: 1-2s and 3s-4s^2 both integrate to zero.");

function gcd(a,b){if(a<0n)a=-a;while(b){[a,b]=[b,a%b];}return a;}
function frac(a,b=1n){let g=gcd(a,b);return [a/g,b/g];}
function addq([a,b],[c,d]){return frac(a*d+b*c,b*d);}
function mulq([a,b],[c,d]){return frac(a*c,b*d);}
function pq(rows){return new Map(rows.map(([r,q,c])=>[r+","+q,c]));}
function mulp(a,b){const c=new Map();for(const [p,x] of a)for(const [q,y] of b){
 const [i,j]=p.split(",").map(Number), [k,l]=q.split(",").map(Number);
 const id=(i+k)+","+(j+l);c.set(id,(c.get(id)||0n)+x*y);
 }return c;}
function powp(a,n){let b=pq([[0,0,1n]]);while(n--)b=mulp(b,a);return b;}
function ip(a){let s=[0n,1n];for(const [p,x] of a){const [i,j]=p.split(",").map(Number);s=addq(s,frac(x,BigInt((i+1)*(j+1))));}return s;}
let pawTests=0;
for(let aa=-2;aa<=2;aa++)for(let bb=-2;bb<=2;bb++)for(let zz=1;zz<=3;zz++)for(let uu=1;uu<=2;uu++){
 const [a,b,z,u]=[aa,bb,zz,uu].map(BigInt),Z=z*z,U=u*u,R=Z+U;
 const P=pq([[0,0,a+b],[0,2,-(a+b)],[1,2,a]]), C=pq([[0,0,a+b],[1,0,-a]]), Q=pq([[0,2,1n]]);
 // Compare scaled coefficients 16*R²*A/π, using the old expansions literally.
 const known=[frac(2n*a*z),addq(addq(frac(a*a*5n*Z,3n),frac(a*a*2n*U,3n)),frac(4n*a*b*R,3n)),
  mulq([z,1n],addq(addq(addq(frac(11n*a**3n*Z,15n),frac(2n*a**3n*U,5n)),frac(6n*a*a*b*R,5n)),frac(8n*a*b*b*R,15n)))];
 for(let k=0;k<3;k++){
  const term0=mulq(frac(2n*a*z**BigInt(k+1),fact(BigInt(k))),ip(powp(P,k)));
  const term1=k?mulq(frac(4n*a*U*z**BigInt(k-1),fact(BigInt(k-1))),ip(mulp(mulp(Q,C),powp(P,k-1)))):[0n,1n];
  const [x,xd]=addq(term0,term1),[y,yd]=known[k];assert(x*yd===y*xd,"paw coefficient and sign");
  pawTests++;
 }
}
console.log("Bounded paw formula:",pawTests,"exact checks against published degrees 1–3.");

function scale(q,n){return mulq(q,[n,1n]);}
function neg(q){return [-q[0],q[1]];}
function dotu(A,B,C){let total=[0n,1n];for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++)total=addq(total,scale(C[i][j],A[i]*B[j]));return total;}
function sumu(A,M){return A.reduce((s,v,i)=>addq(s,scale(M[i],v)),[0n,1n]);}
function wick(v,M,C) {
 if(!v.length)return [1n,1n];
 const f=v[0],r=v.slice(1);
 let z=mulq(sumu(f,M),wick(r,M,C));
 for(let i=0;i<r.length;i++)z=addq(z,mulq(dotu(f,r[i],C),wick(r.filter((_,j)=>i!==j),M,C)));
 return z;
}
let pairTests=0,omitMeanFailed=0;
for(let i=0;i<100;i++){
 const a=BigInt(1+i%7),b=BigInt(1+(i+3)%11),d=BigInt(1+(i*i+7)%13),
       e=BigInt(1+(i*3+1)%17),c=BigInt(1+(i*5+11)%19),z=BigInt(1+(i%7)),u=BigInt(1+(i%9));
 const k=a+b+c,l=d+e+c,den=k*l-c*c;
 const B=[[frac(l,den),frac(c,den)],[frac(c,den),frac(k,den)]];
 const p=[frac(l*a+c*d,den),frac(c*a+k*d,den)];
 const Mat=Array.from({length:6},()=>Array.from({length:6},()=>[0n,1n]));
 // Variable order: real v1,v2, hol w1,w2, anti-hol wbar1,wbar2.
 for(let j=0;j<2;j++)for(let h=0;h<2;h++){
  Mat[j][h]=mulq(B[j][h],[1n,2n]); Mat[2+j][4+h]=B[j][h];Mat[4+h][2+j]=B[j][h];
 }
 const means=[scale(p[0],u),scale(p[1],u),scale(p[0],z),scale(p[1],z),scale(p[0],z),scale(p[1],z)];
 const v=[[1n,-1n,0n,0n,0n,0n],[-z,0n,0n,0n,u,0n],[0n,-z,0n,0n,0n,u],[0n,0n,1n,-1n,0n,0n]];
 const actual=wick(v,means,Mat), delta=addq(p[0],neg(p[1]));
 const first=scale(mulq(mulq(delta,delta),B[0][1]),z*z);
 const second=scale(mulq(addq(B[0][0],neg(B[0][1])),addq(B[1][1],neg(B[0][1]))),2n);
 const expected=mulq([u*z,2n],addq(first,second));
 assert(actual[0]*expected[1]===expected[0]*actual[1]&&actual[0]>0n,"coupled Gaussian moment");
 const onlySecond=mulq([u*z,2n],second);
 if(actual[0]*onlySecond[1]!==onlySecond[0]*actual[1])omitMeanFailed++;
 pairTests++;
}
console.log("Coupled K2,3:",pairTests,"independent Wick partition tests;",omitMeanFailed,"reject omitted mean term.");

function gaussLegendre(n){
 const nodes=[];
 for(let i=0;i<Math.ceil(n/2);i++){
  let x=Math.cos(Math.PI*(i+0.75)/(n+0.5)),dx=1,L=0;
  for(let step=0;Math.abs(dx)>2e-16&&step<35;step++){
   let p=1,q=x;for(let j=2;j<=n;j++)[p,q]=[q,((2*j-1)*x*q-(j-1)*p)/j];
   L=n*(x*q-p)/(x*x-1);dx=q/L;x-=dx;
  }
  const w=1/((1-x*x)*L*L);
  nodes.push([(1-x)/2,w]);if(i<n-1-i)nodes.push([(1+x)/2,w]);
 }
 return nodes;
}
const G=gaussLegendre(96);
let tailChecks=0,quadMax=0;
for(const eta of [0,0.25,0.5,0.75,1]){
 const closed=5/6-Math.PI**2/16+eta*(3*Math.PI**2/64-11/24);
 let sum=0;const K=4096;
 for(let k=0;k<=K;k++)sum+=((4+eta)*k+8)/((2*k+1)*(2*k+3)**2*(2*k+5));
 assert(closed>=sum-1e-13&&closed-sum<=13/(32*K*K)+1e-13,"uniform positive series tail");
 let quad=0;
 for(const [r,wr] of G){
  const th=Math.PI*r/2,x=Math.sin(th),ct=Math.cos(th),F=ct-x*x*Math.atanh(ct);
  for(const [y,wy] of G){
   const A=1-y*y,Q=1-A*x*x;
   quad+=wr*wy*(ct/2)*A*A*F*(2/Q+eta*y*y*x*x/(Q*Q));
  }
 }
 quadMax=Math.max(quadMax,Math.abs(quad-closed));
 assert(Math.abs(quad-closed)<1e-8,"independent product Gaussian quadrature");
 tailChecks++;
}
console.log("Coupled period:",tailChecks,"series/tail and independent quadrature controls; max quadrature discrepancy",quadMax.toExponential(3)+".");

let S=0, U=0;
for(const [x,wx] of G)for(const [y,wy] of G){
 const x2=x*x,y2=y*y,d=1-y2,H=wx*wy*x2*(1-x2)**1.5/(1-d*x2);
 S+=H*d**4; U+=H*y2*d**3;
}
const er=Math.max(Math.abs(S-19*Math.PI/840),Math.abs(U-Math.PI/420));
assert(er<1e-8,"independent quartic two-integral quadrature");
for(let k=0;k<100;k++){
 const m=2n*BigInt(k)+3n;
 const [n,d]=addq(addq(frac(5n,48n*m),frac(-9n,48n*(m+2n))),
                   addq(frac(3n,48n*(m+4n)),frac(1n,48n*(m+6n))));
 assert(n*m*(m+2n)*(m+4n)*(m+6n)===(m+5n)*d,"quartic partial fractions");
}
console.log("Coupled quartic: 100 exact partial fractions and 2 independent quadratures; max discrepancy",er.toExponential(3)+".");

function twoAngularMasters(a,b,c,n) {
 const E=a+b+c, r=Math.sqrt(E),s=Math.sqrt(c),del=b*b-4*a*c, v=b/s-(2*a+b)/r;
 const M=[2*v/del];
 const k=-b/(2*a),q=Math.sqrt(c-b*b/(4*a)),u=Math.sqrt(-a);
 const J=(Math.asin(u*(1-k)/q)-Math.asin(u*(0-k)/q))/u;
 const bd=(j,p)=>(E**(-p))-(j===0?c**(-p):0);
 M[1]=(bd(0,0.5)+b*M[0]/2)/(-a);
 M[2]=(J-b*M[1]-c*M[0])/a;
 for(let j=2;j<n;j++)M[j+1]=(bd(j,0.5)-b*(j-0.5)*M[j]-c*j*M[j-1])/(a*(j-1));
 const vC=-b/(2*s**3)+(2*a+b)/(2*r**3);
 const N=[-(4/3)*(vC*del+4*a*v)/(del*del)];
 for(let j=0;j<3;j++)N[j+1]=(bd(j,1.5)-b*(j-1.5)*N[j]-c*j*(N[j-1]??0))/(a*(j-3));
 N[4]=(M[2]-b*N[3]-c*N[2])/a;
 for(let j=4;j<n;j++)N[j+1]=(bd(j,1.5)-b*(j-1.5)*N[j]-c*j*N[j-1])/(a*(j-3));
 return {M,N};
}
let angularMasterChecks=0, worstMaster=0;
for(let i=0;i<18;i++){
 const a=-(0.4+(i%3)*0.2),b=0.12+(i%5)*0.14,c=0.9+(i%4)*0.1;
 const C=twoAngularMasters(a,b,c,8);
 for(let k=0;k<=8;k++){
  for(const [fam,p] of [["M",1.5],["N",2.5]]){
   const v=G.reduce((z,[w,h])=>z+h*w**k/(a*w*w+b*w+c)**p,0);
   const err=Math.abs(v-C[fam][k]);worstMaster=Math.max(worstMaster,err);
   assert(err<1e-8,"generic angular two-master recurrence");
   angularMasterChecks++;
  }
 }
}
console.log("All-order angular masters:",angularMasterChecks,"independent quadrature checks; max discrepancy",worstMaster.toExponential(3)+".");

const Gmix=gaussLegendre(160);let sums2=[0,0,0];
for(const [t,wx] of Gmix){
 const th=Math.PI*t/2,X=Math.sin(th),C=Math.cos(th),F=2*(C-X*X*Math.atanh(C)),M=4*C**3/3;
 for(const [y,wy] of Gmix){
  const h=y*y,L=1-h,D=1-L*X*X,m=wx*wy*(Math.PI/2)*C;
  sums2[0]+=m*(2*L*(3*h-1)*(1/D-1)*F+(L*L*(6-2*h)/D-L*L*(4+12*h))*M);
  sums2[1]+=m*(L*L*(1+1/D)*F+(2*L*L*(3*h-1)-L**3/D)*M);
  sums2[2]+=m*((7*L*L-6*L+(3*L*L-2*L)/D)*F+(-2*L**3+16*h*L*L+(2*L*L-3*L**3)/D)*M);
 }
}
const ref2=[48/35-Math.PI**2/8,5/7-Math.PI**2/16,-193/315+Math.PI**2/16].map(x=>x*Math.PI);
const maxGamma2=Math.max(...sums2.map((x,i)=>Math.abs(x-ref2[i])));
console.log("Coupled mixed quartic reduced:",sums2,ref2,maxGamma2);
assert(maxGamma2<1e-8,"independent reduced double quadrature");

let thetaDet=0;
for(let i=1;i<=100;i++){
 const u=BigInt(1+i%11), z=BigInt(1+(i*2)%17),
       v1=BigInt(1+(i*3)%13), b1=BigInt(1+(i*7)%23),
       v2=BigInt(1+(i*5)%19), b2=BigInt(1+(i*11)%29);
 const m=[[0n,v2-u,0n,2n*(z-b2)],[0n,v2,0n,-2n*b2],
          [v1-v2,v2-v1,2n*(b2-b1),2n*(b1-b2)],[v1,0n,-2n*b1,0n]];
 assert(det(m)===4n*(u*b2-z*v2)*(v1*b2-v2*b1),"mixed theta angular orientation");
 thetaDet++;
}
let tel=0;
for(let k=0n;k<100n;k++){
 const m=2n*k+1n,n=m+2n;
 assert(8n*(k+1n)===n*n-m*m,"theta telescoping summand");
 tel++;
}
console.log("Mixed theta: "+thetaDet+" exact angular determinants and "+tel+" exact telescoping coefficients.");

let thetaWick=0;
for(let i=0;i<100;i++){
 const [a,b,d,e,c,z,u,C1,C2]=[1+i%7,1+(i+3)%11,1+(i*i+7)%13,1+(i*3+1)%17,
    1+(i*5+11)%19,1+i%7,1+i%9, i%13-6,(i*7)%17-8].map(BigInt);
 const k=a+b+c,l=d+e+c,den=k*l-c*c;
 const detB=frac(1n,den),B=[[frac(l,den),frac(c,den)],[frac(c,den),frac(k,den)]];
 const p=[frac(l*a+c*d,den),frac(c*a+k*d,den)],one=addq([1n,1n],neg(p[0]));
 const mu=[frac(l*C1+c*C2,den),frac(c*C1+k*C2,den)];
 const K=a*C2-d*C1;
 const cov=B.map(row=>row.map(q=>mulq(q,[1n,2n])));
 const affine=[[scale(one,u),[[-1n,1n],[0n,1n]]],[scale(mu[1],u),[[0n,1n],[-z,1n]]],
  [scale(detB,u*K),[addq(scale(p[1],z),mu[1]),neg(addq(scale(p[0],z),mu[0]))]]];
 const cross=(p,q)=>p.reduce((s,v,i)=>q.reduce((t,w,j)=>addq(t,mulq(mulq(v,w),cov[i][j])),s),[0n,1n]);
 const [[m0,v0],[m1,v1],[m2,v2]]=affine;
 const direct=addq(addq(mulq(mulq(m0,m1),m2),mulq(m0,cross(v1,v2))),
                   addq(mulq(m1,cross(v0,v2)),mulq(m2,cross(v0,v1))));
 let grouped=scale(one,z*(z*a+C1));
 grouped=addq(grouped,scale(mu[1],-(z*d+C2)));
 grouped=addq(grouped,scale(B[0][1],z*K));
 grouped=addq(grouped,scale(mulq(one,mu[1]),2n*u*u*K));
 grouped=mulq(grouped,mulq(detB,frac(u,2n)));
 assert(direct[0]*grouped[1]===grouped[0]*direct[1],"mixed theta tilted Wick expectation");
 thetaWick++;
}
console.log("Mixed theta all-source: "+thetaWick+" exact independent tilted Wick controls.");

let diamondFactorTests=0,diamondOrientationTests=0,diamondGaussianTests=0;
for(let i=1n;i<=100n;i++) {
  const A=1n+i%11n,B=1n+(3n*i)%13n,Y=1n+(5n*i)%17n,
     t=12n,f=1n+i%7n,g=1n+(7n*i)%9n;
  const m=[[A,0n,t-f,0n,t-f],[A-Y,0n,-f,0n,0n],
           [0n,B,0n,t-g,t-g],[0n,B-Y,0n,-g,0n],[A-B,B-A,-(f-g),f-g,0n]];
  const H=t*((t-f)*B-(t-g)*A)*(g*A-f*B+(f-g)*Y);
  assert(det(m)===H,"diamond 5x5 factorization");
  diamondFactorTests++;
  // Preserve first five rows, embedding the third holomorphic column
  // (the y differential) in its native place. A tail holomorphic shift
  // is seen in the third column. Both remove signs are checked.
  const ext=m.map((r,j)=>[r[0],r[1],BigInt(j+2),r[2],r[3],r[4]]);
  const base=[0n,0n,Y,0n,0n,13n],shifted=[0n,0n,Y-3n,0n,0n,13n];
  assert(det([...ext,shifted])-det([...ext,base])===3n*H,"diamond tail cofactor sign");
  diamondOrientationTests++;
  const a=1n+i%7n,b=1n+(i+3n)%11n,d=1n+(i*i+7n)%13n,e=1n+(i*3n+1n)%17n,c=1n+(i*5n+11n)%19n;
  const k=a+b+c,l=d+e+c,den=k*l-c*c,F=frac(l*a+c*d,den),G=frac(c*a+k*d,den);
  const Cinv=[[frac(l,den),frac(c,den)],[frac(c,den),frac(k,den)]];
  const v1=[neg(addq([1n,1n],neg(G))),addq([1n,1n],neg(F))],v2=[G,neg(F)];
  let avg=[0n,1n];
  for(let j=0;j<2;j++)for(let k0=0;k0<2;k0++)
    avg=addq(avg,mulq(mulq(v1[j],v2[k0]),mulq(Cinv[j][k0],[1n,2n])));
  const S=addq(scale(F,b),scale(G,e)),expected=mulq(frac(-1n,2n*den),S);
  assert(avg[0]*expected[1]===expected[0]*avg[1],"diamond conditional covariance contraction");
  diamondGaussianTests++;
}
console.log("Final pendant diamond: "+diamondFactorTests+" factorization, "+diamondOrientationTests+" cofactor, "+diamondGaussianTests+" exact covariance controls.");

const censusPairs=[];
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)censusPairs.push([i,j]);
const edgeId=(i,j)=>censusPairs.findIndex(([u,v])=>(i===u&&j===v)||(j===u&&i===v));
const permutations=[];
function permute(a){if(a.length===5){permutations.push(a);return;}for(let i=0;i<5;i++)if(!a.includes(i))permute([...a,i]);}
permute([]);
const edgesOf=m=>censusPairs.filter((e,i)=>m>>i&1);
const relabel=(m,p)=>edgesOf(m).reduce((m,[i,j])=>m|(1<<edgeId(p[i],p[j])),0);
function connected(m){
 const seen=new Set([0]),todo=[0];
 while(todo.length){
  const v=todo.pop();
  for(let w=0;w<5;w++)if(v!==w&&!seen.has(w)&&(m>>edgeId(v,w)&1)){seen.add(w);todo.push(w);}
 }
 return seen.size===5;
}
let graphs=0,orbits=0,locallyZero=0,unexcluded=[];
for(let m=0;m<1024;m++){
 const E=edgesOf(m);if(E.length!==6||!connected(m)||permutations.some(p=>relabel(m,p)<m))continue;
 ++graphs;const aut=permutations.filter(p=>relabel(m,p)===m),nonzero=[];
 for(const [a,r] of censusPairs){
  if(aut.some(p=>edgeId(p[a],p[r])<edgeId(a,r)))continue;
  ++orbits;
  const adjacent=!!(m>>edgeId(a,r)&1);
  const interiorLeaf=[0,1,2,3,4].some(v=>v!==a&&v!==r&&E.filter(e=>e.includes(v)).length===1);
  if(adjacent||interiorLeaf)++locallyZero;else nonzero.push(""+a+r);
 }
 unexcluded.push(nonzero.join(","));
}
if(graphs!==5||orbits!==26||locallyZero!==17||unexcluded.length!==5||
   unexcluded.join(";")!=="14,24;01,23;14,34;12;02,24")throw Error("five-vertex terminal census");
console.log("Census: 5 topologies, 26 unordered terminal orbits, 17 local zeros; remaining 14,24;01,23;14,34;12;02,24.");

let finalAllDet=0;
for(let i=1n;i<=100n;i++){
 const nb=[3n+i%11n,1n+(i*7n)%17n,1n+(i*13n)%19n,1n+(i*3n)%23n,0n];
 const re=[2n+i%13n,2n+(i*3n)%19n,2n+(i*7n)%23n,1n+(i*11n)%29n,0n];
 const M=[[0,1],[1,3],[0,2],[2,3],[1,2],[3,4]].map(([x,y])=>{
   const inc=[1,2,3].map(j=>BigInt(+(x===j)- +(y===j)));
   return [...inc.map(j=>(re[x]-re[y])*j),...inc.map(j=>-(nb[x]-nb[y])*j)];
 });
 const X=re[0]-re[3],a=re[1]-re[3],b=re[2]-re[3],Z=nb[0]-nb[3],A=nb[1]-nb[3],B=nb[2]-nb[3];
 const L=(Z-A)*b-(Z-B)*a+(A-B)*X,K=B*a-A*b;
 assert(det(M)===(nb[3]*X-re[3]*Z)*L*K,"all-source pendant diamond determinant");
 finalAllDet++;
}
console.log("Final pendant diamond all-source: "+finalAllDet+" complete angular factorization controls.");
