# One authenticated j=80 high-native physical shape-band witness

**Cold arithmetic result.** Both the original and independent exact directed checkers at mode \(j=80\) and \(b\in[80,81]\) exited 0 with matching exact integer enclosures. In the original positive linked covariance normalizations, its *single-mode* contribution integrated across the exact physical source band is enclosed by
\[
\begin{array}{rcl}
 10^{18}\,\int_{80}^{81}\gamma_{160}(2b)\,R_{1,80}(b)\,db
  &\in&[38546888631653,38579168299241],\\
 10^{18}\,\frac12\int_{80}^{81}\gamma_{160}(2b)\,R_{3,80}(b)\,db
  &\in&[19195130866457,19216873854942].
\end{array}
\]
Here \(R_{m,j}(b)=\Delta_j+\int_0^1 A_m(bX)\rho_j(X)dX\), with the actual BetaPrime(3/2,1/2) and BetaPrime(3/2,3/2) pins for \(m=1,3\) respectively. This is neither the sum over modes nor the signed J integrand.

## Exact checks and reduction

The read-only published modules base.py and oldbase.py from the [published high-native dependency packet](../../certificates/ht-dn-linked-native-source-fifty-six-to-sixty-four/) were checked by their pinned SHA256 hashes. At j=80 the authenticated integer Catalan recurrence gives \(I_k>0\) for \(0\le k\le81\). The exact native coefficient identity makes the density in Bernstein degree \(N=2j+3\) have coefficient
\[
 \frac{24(2j)!}{5\,4^j N!}I_k
\]
on the positive range, zero afterwards. The checker verifies all 82 exact signed finite differences and the signed mass identity. It separately compares all coefficients with the legacy Fraction \(\mathrm{modes\_bern}\) output, multiplied by \((1-X)^2\) in the correct degree. The antiderivative uses Bernstein control points given by prefix sums of \(I_k\) divided by \(N+1\). Nine exact points independently compare it with the direct fully expanded power-basis antiderivative (including both ends); every one of 112 nonuniform X bin masses is positive and sums exactly to the authenticated total. This fixed chart concentrates dyadic bins at the physical high-mode left edge rather than paying the first global coarse bin.

The exact active mass is authenticated in two ways: the normalized \(B(j+1/2,3/2)+B(j+3/2,3/2)\) beta recurrence and the original finite signed binomial expansion against the active Beta(3/2,7/2) moments. The old exact positive pin fixed-point routine directed 223 distinct pin arguments; endpoint monotonicity encloses the full slab and original B/C factors, with no sampled quadrature assumption. Finally n=160 integrated source weight was computed by the proven 384-bit bridge and compared with the independent reciprocal-exp/polynomial anchor at both b endpoints. All arguments, cell masses, interval products and printed decimal enclosures are exact integer or rational operations.

## Exact receipt

```text
CA_J80_1E18 1232667570352943 1232667570352944
CM_J80_1E18 21768365822039 21768365822040
DELTA_J80_1E18 1210899204530903 1210899204530904
SHAPE_B_J80_b80_81_OUTWARD_1E18 1227893829686453 1228922084003763
SHAPE_C_J80_b80_81_OUTWARD_1E18 611452275076559 612144888212049
INTEGRATED_B_J80_b80_81_OUTWARD_1E18 38546888631653 38579168299241
INTEGRATED_C_J80_b80_81_OUTWARD_1E18 19195130866457 19216873854942
HIGH_NATIVE_J80_ONE_MODE_SHAPE_MASS_PASS 82 9 112 223
```

## Standalone replay

Save as `witness.cjs` and run `node witness.cjs /path/to/the/published/dependency/packet` with Node and Python 3 installed. The two files in the dependency directory are read only and SHA-pinned by the program. One mode and one source band are used. The replay is not an integral over the remaining modes or source bands.

```javascript
// Exact high-range Poisson band weights; bounded arithmetic-only pilot.
// No angle/radial physics, no compact J inference.
"use strict";
const S=1n<<384n, LAM_MAX=162n;
const min=(a,b)=>a<b?a:b, max=(a,b)=>a>b?a:b;
function insist(test,msg){if(!test)throw Error(msg);}
function ceil(n,d){insist(n>=0n&&d>0n,"ceil domain");return(n+d-1n)/d;}
function rationalCheck(p,d){
 insist(p>=0n&&d>0n&&p<=LAM_MAX*d,"argument outside [0,162]");
}
function outwardSquare(l,u,k){
 insist(0n<=l&&l<=u&&u<=S,"square seed");
 for(let i=0;i<k;i++){l=l*l/S;u=min(S,ceil(u*u,S));}
 return [l,u];
}
function expNegative(p,d){
 rationalCheck(p,d);
 const D0=512n*d;
 let an=1n,dn=1n,pow=1n, lower;
 for(let n=1;n<=80;n++){
  pow*=-p;
  an=BigInt(n)*D0*an+pow;
  dn*=BigInt(n)*D0;
  if(n===79)lower=an*S/dn;
 }
 const ans=outwardSquare(lower,ceil(an*S,dn),9);
 insist(ans[1]-ans[0]<1n<<12n,"wide exp interval");
 if(p!==0n)insist(ans[0]>0n,"zero low exp");
 return ans;
}
// Independent positive-series reciprocal at a different reduction radius.
function expNegativeIndependent(p,d){
 rationalCheck(p,d);
 const D0=64n*d;
 let an=1n,dn=1n,pow=1n;
 for(let n=1;n<=128;n++){
  pow*=p;an=BigInt(n)*D0*an+pow;dn*=BigInt(n)*D0;
 }
 const td=dn*129n*D0*(130n*D0-p);
 const tn=pow*p*130n*D0;
 const upperNum=an*(td/dn)+tn; // td is exactly divisible by dn
 return outwardSquare(S*td/upperNum,ceil(S*dn,an),6);
}
// Q_n(x)=exp(-x) sum_{k=0}^n x^k/k!, in increasing n.
function survivals(p,d,nmax=258){
 const [el,eu]=expNegative(p,d);
 let an=1n,dn=1n,pow=1n, out=[];
 for(let n=0;n<=nmax;n++){
  if(n){pow*=p;an=BigInt(n)*d*an+pow;dn*=BigInt(n)*d;}
  let l=el*an/dn,u=min(S,ceil(eu*an,dn));
  insist(l<=u && u-l<1n<<256n,"wide or crossed survival interval n="+n);
  if(n)insist(out[n-1][0]<=u,"survival n-monotonicity");
  out.push([l,u]);
 }
 return out;
}
function survivalIndependent(p,d,n,eI){
 let fac=1n;for(let k=1;k<=n;k++)fac*=BigInt(k);
 let invFactNumerator=fac, num=0n;
 for(let k=0;k<=n;k++){
  num+=invFactNumerator*p**BigInt(k)*d**BigInt(n-k);
  if(k<n)invFactNumerator/=BigInt(k+1);
 }
 let den=fac*d**BigInt(n);
 return [eI[0]*num/den,min(S,ceil(eI[1]*num,den))];
}
function overlap(a,b){return max(a[0],b[0])<=min(a[1],b[1]);}
// Endpoint arguments are x=2b; db=dx/2. Q_n decreases in x.
function bandMass(A,B,n){
 insist(A[n][1]>=B[n][0],"survival x-monotonicity");
 let l=max(0n,A[n][0]-B[n][1])/2n,u=ceil(A[n][1]-B[n][0],2n);
 insist(l<=u&&u-l<1n<<257n,"wide or crossed band mass");
 return [l,u];
}
function out18(a){
 const d=10n**18n;return [String(a[0]*d/S),String(ceil(a[1]*d,S))];
}


const A=x=>x<0n?-x:x, gcd=(x,y)=>y?gcd(y,x%y):A(x);
function Q(x,y=1n){x=BigInt(x);y=BigInt(y);if(!y)throw Error('zero denominator');const g=gcd(x,y)*(y<0n?-1n:1n);return [x/g,y/g]}
const add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),eq=(x,y)=>x[0]===y[0]&&x[1]===y[1],rat=(x,y)=>Q(x[0]*y[1],x[1]*y[0]);

const K=1000000000n, zz=0n,o=K, r=(n,d=1)=>BigInt(n)*K/BigInt(d);
const lo=(a,b)=>a*b/K, hi=(a,b)=>(a*b+K-1n)/K, dl=(a,b)=>a*K/b, dh=(a,b)=>(a*K+b-1n)/b;
const isq=n=>{if(n===0n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2)),y;while((y=(x+n/x)/2n)<x)x=y;return x};
function exp(x){let a=x/32n,b=(x+31n)/32n,L=o,U=o, tl=o,tu=o;for(let i=1n;i<=12n;i++){tl=lo(tl,a)/i;tu=(hi(tu,b)+i-1n)/i;if(i%2n){L-=tu;U-=tl}else{L+=tl;U+=tu}} L-=hi(tu,b)/13n+1n;for(let k=0;k<5;k++){L=lo(L,L);U=hi(U,U)}return [L,U]}

const NS=128,piL=3141590000n,piH=3141600000n;
function exL(x){return x>=24n*K?0n:exp(x)[0]}
function exU(x){return x>=24n*K?1n:exp(x)[1]}
function dL(x){return o-exU(x)} function dU(x){return o-exL(x)}
let dcache=new Map;
function dig(ids){
 if(!ids)return [0n,0n,0n,0n];
 if(dcache.has(ids))return dcache.get(ids);
 let xl=BigInt(ids)*K/4096n,xu=(BigInt(ids)*K+4095n)/4096n;
 let A=0n,B=0n,C=0n,D=0n;
 for(let i=0;i<NS;i++){
  let a=r(i,NS),b=r(i+1,NS),aL=lo(a,a),aH=hi(a,a),bL=lo(b,b),bH=hi(b,b);
  let d0=lo(o+aL,o+aL),d1=hi(o+bH,o+bH);
  let l0=dL(lo(xl,aL)),h0=dU(hi(xu,bH)),l1=dL(dl(xl,bH)),h1=aL===0n?o:dU(dh(xu,aL));
  A+=lo(dl(aL,d1),l0)+lo(dl(o,d1),l1);
  B+=hi(dh(bH,d0),h0)+hi(dh(o,d0),h1);
  C+=lo(dl(aL,hi(d1,o+bH)),l0+l1);
  D+=hi(dh(bH,lo(d0,o+aL)),h0+h1);
 }
 let V=[dl(4n*A,BigInt(NS)*piH),dh(4n*B,BigInt(NS)*piL),dl(16n*C,BigInt(NS)*piH),dh(16n*D,BigInt(NS)*piL)];
 dcache.set(ids,V);return V;
}

const py="import sys, json, resource, hashlib\nfrom math import comb, factorial\nfrom fractions import Fraction as F\nfrom pathlib import Path\nsys.dont_write_bytecode=True\nresource.setrlimit(resource.RLIMIT_AS,(192<<20,192<<20))\nresource.setrlimit(resource.RLIMIT_CPU,(8,9))\nP=Path(sys.argv[1])\nfor name,sha in {'base.py':'97b3046e40f4c893ca056d9a7afcbc3cbb4318e26943aa4086a5e88921371f04','oldbase.py':'3ae69c2e1d3efda3c937d749d888b1c01e6e4e0ee597b1754a7f71eaf42baf13'}.items():\n assert hashlib.sha256((P/name).read_bytes()).hexdigest()==sha\nsys.path.insert(0,str(P))\nfrom base import modes_bern\nj=80; n=2*j+3; d=n-2; e=j+1\nfac=[factorial(i) for i in range(2*j+6)]\nA=[1]\nfor r in range(e):\n a,rem=divmod((3*r+e+8)*A[r]-(2*r+2*e+6)*(A[r-1] if r else 0),r+1)\n assert not rem; A.append(a)\ndef a(r): return A[r] if r>=0 else 0\ndef c(r): return a(r)-2*a(r-1) if r>=0 else 0\nI=[k*(a(e-k)+c(e-k))+a(e-k-1)+2*c(e-k-1) for k in range(e+1)]\nassert min(I)>0\ncf=[12*4**(j-l)*(j-l+1)*(fac[j]//fac[l]) for l in range(j+1)]\ntf=[fac[2*(j-l)+3]//(fac[j-l]*fac[j-l+1])*(fac[j]//fac[l]) for l in range(j+1)]\ndef SW(p,l):\n if not l: return 1\n lo=p+l+1; hi=p+2*l-1\n if lo>hi: return p\n if lo>0: return p*(fac[hi]//fac[lo-1])\n if hi<0: return p*((-1)**(l-1))*(fac[-lo]//fac[-hi-1])\n return 0\ndef vip(p): return sum(SW(p,l)*((2*p+1)*tf[l]+cf[l]) for l in range(j+1))\nvals=[vip(-i) for i in range(e+1)]\nfor k,v in enumerate(I): assert sum((-1)**i*comb(k,i)*vals[i] for i in range(k+1))==6*fac[j]*v\nassert vip(1)==6*fac[j]*sum(I)\nscale=F(24*fac[2*j],5*4**j*fac[n])\nIb=I+[0]*(n+1-len(I))\nqb=modes_bern(j)\nassert len(qb)==d+1\nfor k in range(d+1): assert qb[k]*F(comb(d,k),comb(n,k))==scale*Ib[k]\npref=[0]\nfor v in Ib: pref.append(pref[-1]+v)\nD=n+1; den=1024\nbins=[0]+list(range(1,33))+list(range(34,65,2))+list(range(68,129,4))+list(range(136,257,8))+list(range(272,513,16))+list(range(544,1025,32))\nassert len(bins)==113 and bins[-1]==den\ndef bern_ant(w):\n return scale*F(sum(pref[k]*comb(D,k)*w**k*(den-w)**(D-k) for k in range(D+1)),D*den**D)\npowcoeff=[0]*(n+1)\nfor k,v in enumerate(Ib):\n if v:\n  for r in range(n-k+1): powcoeff[k+r]+=v*comb(n,k)*(-1)**r*comb(n-k,r)\npp=[F(0)]+[F(v,i+1) for i,v in enumerate(powcoeff)]\ndef power_ant(w):\n x=F(w,den);out=F(0)\n for v in pp[::-1]:out=out*x+v\n return scale*out\nfor w in [0,1,16,32,64,128,256,512,1024]:\n assert bern_ant(w)==power_ant(w)\nant=[bern_ant(w) for w in bins]\nmass=[b-a for a,b in zip(ant,ant[1:])]\nM=scale*F(sum(I),D)\nassert ant[0]==0 and ant[-1]==M and sum(mass)==M and min(mass)>0\na=[F(1)]\nfor k in range(j+1): a.append(a[-1]*F(2*k+1,2*k+4))\nCA=(a[j]+a[j+1])/(1+a[1])\nm=F(1);a0=F(0)\nfor k in range(2*j+1):\n a0+=(-2)**k*comb(2*j,k)*m\n m*=F(2*k+3,2*k+10)\nassert a0==CA\ndelta=CA-M\nassert 0<M<CA<1 and delta>0\ndef rational(x):return [str(x.numerator),str(x.denominator)]\nprint(json.dumps({'j':j,'N':n,'bins':bins,'mass':[rational(m) for m in mass],'M':rational(M),'CA':rational(CA),'Delta':rational(delta),'signed_rows':len(I),'power_anchors':9}))\n";

const child=require("child_process").spawnSync("python3",["-c",py,require("node:path").resolve(process.argv[2] || ".")],{
 encoding:"utf8",timeout:8500,maxBuffer:1<<20,env:{...process.env,PYTHONDONTWRITEBYTECODE:"1"}
});
if(child.error||child.status!==0)throw Error("auth native shape stop: "+(child.stderr??"")+" "+(child.error??""));
const data=JSON.parse(child.stdout);
const fq=a=>Q(a[0],a[1]), gt=(a,b)=>a[0]*b[1]>b[0]*a[1];
insist(data.j===80&&data.N===163&&data.signed_rows===82&&data.power_anchors===9,"native metadata");
const z=Q(0),delta=fq(data.Delta), M=fq(data.M), CA=fq(data.CA), masses=data.mass.map(fq);
insist(masses.length===112&&masses.every(m=>gt(m,z))&&eq(masses.reduce(add,z),M)&&eq(add(delta,M),CA),"positive mass transfer");
let B=[delta,delta], C=[delta,delta];
for(let i=0;i<masses.length;i++){
 const a=data.bins[i], b=data.bins[i+1], m=masses[i];
 // X=a/1024, b_source in [80,81], dig ids/4096.
 const idsL=80*4*a, idsU=81*4*b;
 const ll=dig(idsL), uu=dig(idsU);
 insist(ll[0]<=uu[1]&&ll[2]<=uu[3],"pin directed parity "+i);
 B[0]=add(B[0],mul(m,Q(ll[0],K))); B[1]=add(B[1],mul(m,Q(uu[1],K)));
 C[0]=add(C[0],mul(m,Q(ll[2],K))); C[1]=add(C[1],mul(m,Q(uu[3],K)));
}
C=C.map(v=>mul(v,Q(1,2)));
insist(gt(B[0],delta)&&gt(C[0],mul(delta,Q(1,2)))&&gt(CA,B[1])&&gt(mul(CA,Q(1,2)),C[1]),"direction or scale of native pins");
const loT=survivals(160n,1n,160), hiT=survivals(162n,1n,160);
for(const x of [160n,162n]){
 const tab=x===160n?loT:hiT;
 const ref=survivalIndependent(x,1n,160,expNegativeIndependent(x,1n));
 insist(overlap(tab[160],ref),"high Poisson n=160 independent anchor");
}
const [wL,wU]=bandMass(loT,hiT,160);
const bounds=(b)=>[mul(b[0],Q(wL,S)),mul(b[1],Q(wU,S))];
const bOut=bounds(B),cOut=bounds(C);
const floorQ=(x,scale)=>x[0]*scale/x[1];
const ceilQ=(x,scale)=>ceil(x[0]*scale,x[1]);
const show=(label,l,r)=>console.log(label,String(floorQ(l,10n**18n)),String(ceilQ(r,10n**18n)));
show("CA_J80_1E18",CA,CA); show("CM_J80_1E18",M,M); show("DELTA_J80_1E18",delta,delta);
show("SHAPE_B_J80_b80_81_OUTWARD_1E18",...B);show("SHAPE_C_J80_b80_81_OUTWARD_1E18",...C);
show("INTEGRATED_B_J80_b80_81_OUTWARD_1E18",...bOut);show("INTEGRATED_C_J80_b80_81_OUTWARD_1E18",...cOut);
console.log("HIGH_NATIVE_J80_ONE_MODE_SHAPE_MASS_PASS",data.signed_rows,data.power_anchors,masses.length,dcache.size);

```
