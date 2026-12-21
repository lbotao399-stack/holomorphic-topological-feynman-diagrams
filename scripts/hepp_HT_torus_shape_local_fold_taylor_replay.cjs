// Local bivariate fold certificate by signed degree-5 Taylor jets.
const M=70,R0=110,R=109,D=50000000,
      a0=2233876,b0=50000000,c2=7500000,k0=72125000,
      at=5865, bx=1500000, dt=0.00012, dx=0.03, xiMin=1.4125, rhoMax=.842;
const K=5,ix=[],iy=[],idx=Array.from({length:K+1},()=>[]);
for(let d=0;d<=K;d++)for(let i=0;i<=d;i++){const j=d-i;idx[i][j]=ix.length;ix.push(i);iy.push(j)}
const px=ix.map((i,z)=>i?idx[i-1][iy[z]]:-1),py=iy.map((j,z)=>j?idx[ix[z]][j-1]:-1);
const J=ix.length,P=new Float64Array(J),X=new Float64Array(J),Y=new Float64Array(J);
const q=(u,v)=>a0*u*u+c2*u*v+b0*v*v;
const E=[];
for(let u=0;u<=6*R0;u++)for(let v=-2*R0;v<=2*R0;v++)
 if(u!==v&&(u>0||v>0)&&q(u,v)<=D*R0**2)
 E.push([q(u+1,v+1),q(u,v+1),q(u-1,v-1),q(u,v-1),q(u,v),at*u*u,at*(u+1)**2,at*(u-1)**2,u-v]);
function factor(x,y,a,b){for(let k=0;k<J;k++)y[k]=x[k]+(px[k]<0?0:a*y[px[k]])+(py[k]<0?0:b*y[py[k]])}
let mass=0,count=0;
function term(f,A,B,C,F,a,b,j,n,p){
 X.fill(0);X[0]=1;
 factor(X,Y,a/A,j/A);
 factor(Y,X,b/B,j/B);
 factor(X,Y,b/C,n/C);
 factor(Y,X,b/F,p/F);
 mass+=Math.abs(f);count++;
 for(let k=0;k<J;k++)P[k]+=f*X[k]*((ix[k]+iy[k])%2?-1:1);
}
for(let m=1;m<=M;m++){
 const k=m*m,n=(m-1)**2,p=(m+1)**2;
 for(const [a,b,c,d,e,s,s1,s2,w] of E){
  const A=a+k*k0,B=b+k*k0,C=e+n*k0,F=e+p*k0;
  const Z=c+k*k0,W=d+k*k0;
  term(k*w*(D/A)*(D/B)*(D/C)*(D/F),A,B,C,F,s1,s,k*bx,n*bx,p*bx);
  term(-k*w*(D/Z)*(D/W)*(D/C)*(D/F),Z,W,C,F,s2,s,k*bx,n*bx,p*bx);
 }
}
const S=Math.ceil(mass*(1+1e-8)),eta=1/40;
if(count>=20000000)throw Error("roundoff analysis count");
const weights=ix.map((i,k)=>{let n=i+iy[k];return 1e-8*S*(n+1)*(n+2)*(n+3)/6*eta**n});
const sumM=M*(M+1)*(2*M+1)/6;
const tail=200*rhoMax**6/(3*(M-1)**3)+600*sumM/R**6;
function remainder(i,j){
 const k=i+j;
 let err=1.1*S*84*eta**6;for(let z=0;z<k;z++)err*=6-z;
 return err/(dt**i*dx**j);
}
function fnEval({i=0,j=0,x=null,y=null}={}){
 const arr=new Map();let er=0;
 for(let k=0;k<J;k++){
  const a=ix[k],b=iy[k];if(a<i||b<j)continue;
  let den=dt**i*dx**j,num=1;for(let z=0;z<i;z++)num*=a-z;for(let z=0;z<j;z++)num*=b-z;
  const w=num/den, Xp=x===null?1:x**(a-i),Yp=y===null?1:y**(b-j);
  const key=(x===null?a-i:0)+','+(y===null?b-j:0);
  arr.set(key,(arr.get(key)||0)+P[k]*w*Xp*Yp);er+=weights[k]*Math.abs(w*Xp*Yp);
 }
 let mid=arr.get('0,0')||0,off=0;for(const [k,v]of arr)if(k!=='0,0')off+=Math.abs(v);
 let tt=tail*(i===1?200:j===1?5/xiMin:j===2?30/xiMin**2:1);
 const eps=er+remainder(i,j)+tt+1e-6;
 return {finite:[mid-off,mid+off],tail:tt,remainder:remainder(i,j),round:er,interval:[mid-off-eps,mid+off+eps]};
}
const report={M,R0,reps:E.length,count,mass:S,tail,
 Tt:fnEval({i:1}),Txx:fnEval({j:2}),
 leftXi:fnEval({j:1,y:-1}),rightXi:fnEval({j:1,y:1}),
 lowShape:fnEval({x:-1,y:0}),highShape:fnEval({x:1,y:0}),
 highShapeSlope:fnEval({x:1,y:0,j:1}),
 center:fnEval({x:0,y:0}),
 coefficients:Array.from(P)};
const hsl=report.highShapeSlope.interval;
if(report.Tt.interval[0]<=0||report.Txx.interval[0]<=0||report.leftXi.interval[1]>=0||report.rightXi.interval[0]<=0||report.lowShape.interval[1]>=0||report.highShape.interval[0]-.03*Math.max(Math.abs(hsl[0]),Math.abs(hsl[1]))<=0)
 throw Error("certificate failed "+JSON.stringify(report));
if(typeof console!=="undefined")console.log(JSON.stringify(report));