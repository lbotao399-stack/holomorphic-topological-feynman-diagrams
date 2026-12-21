const N=+process.argv[2]||2200,B=131072,J=34; const coef=[12,-12,-12,12];
const C=(n,k)=>{let f=1;for(let j=1;j<=k;j++)f=f*(n+1-j)/j;return Math.round(f)};
const gcd=(x,y)=>y?gcd(y,x%y):x<0n?-x:x;
function sumR(lst){let a=0n,b=1n;for(let [p,q] of lst){a=a*q+p*b;b*=q;let g=gcd(a,b);a/=g;b/=g;}return Number(a)/Number(b);}
const mom=Array.from({length:J+1},(_,n)=>sumR(Array.from({length:n+1},(_,l)=>coef.map((c,k)=>[BigInt(C(n,l)*c)*(-1n)**BigInt(n-l)*2n, 5n*2n**BigInt(n-l)*BigInt(l+2*k+2)])).flat()));
const ds=[2,3].map(m=>Array.from({length:B+1},(_,i)=>{let r=i/B,x=-r/(1+r/2),s=0;for(let j=J;j>=0;j--)s=s*x+C(m+j-1,j)*mom[j];return 1-s/(1+r/2)**m;}));
const D=(m,l,h)=>[Math.max(0,ds[m-2][Math.max(0,Math.floor(B*l-1e-7))]-2e-12),ds[m-2][Math.min(B,Math.ceil(B*h+1e-7))]+2e-12];
function F(b){let lo=0,hi=0; const H=(f,g)=>f**3+f*f*g+f*g*g+g**3,g=1+b/2;
for(let i=0;i<N;i++){const R0=i/N,R1=(i+1)/N,X=R0*R0,Y=R1*R1;
 for(let k=0;k<2;k++){
 const th0=k?1/(1+Y):X/(1+X),th1=k?1/(1+X):Y/(1+Y),f=1+b*(th0-.5),v=1+b*(th1-.5);
 const f0=f**4,f1=v**4,h0=b*H(f,g)/4,h1=b*H(v,g)/4;
 for(let j=0;j<N;j++){let q0=j/N,q1=(j+1)/N;
 let W0=(1-q1)**4*2/(1+Y),W1=(1-q0)**4*2/(1+X);
 let G0=k?X/(X+q1):1/(1+Y*q1),G1=k?Y/(Y+q0):1/(1+X*q0);
 let r0=Math.sqrt((1-q1)*G0),r1=Math.sqrt((1-q0)*G1),[A0,A1]=D(2,r0,r1),[P0,P1]=D(3,r0,r1);
 let L=f0*G0*A0-h1*G1*G1*P1-1e-12,U=f1*G1*A1-h0*G0*G0*P0+1e-12;
 lo+=(L<0?W1:W0)*L;hi+=(U<0?W0:W1)*U;
 }}}
 const ans=[lo/N/N-1e-7,hi/N/N+1e-7];console.log({N,b,ans});return ans;
}
const A=F(.562),B0=F(.5673);if(!(A[0]>.00008&&B0[1]<-.00008))throw Error("fixed-Gaussian far/equality separation failed");
