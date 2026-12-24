
const S=10000000000n;
const ceil=(a,b)=>(a+b-1n)/b;
function isqrt(n){if(n<2n)return n;let l=1n,h=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(l+1n<h){let m=(l+h)>>1n;if(m*m<=n)l=m;else h=m;}return l;}

function runC(n0,which,wick){const n=BigInt(n0);let total=0n;
 for(let j=0n;j<n;j++)for(let i=0n;i<n;i++){
  let y=(which===0?0n:n)+j, Y=y+1n, z=i,Z=i+1n;
  let A_num=(2n*n-y)*n*n, A_den=A_num+z*z*y;
  let Aq=ceil(A_num*S*S,A_den), AH=isqrt(Aq); if(AH*AH<Aq)AH++;
  let Q_num=z*z*y,Q_den=(2n*n-y)*n*n+z*z*(2n*y-2n*n);
  let QL=isqrt((Q_num*S*S)/Q_den);
  let b1num,b1den,b2num,b2den,cnum,cden;
  if(wick){
    b1num=Z*Z*Y; b1den=2n*(n*n*n+Z*Z*(2n*Y-n));
    b2num=which===0?n-y:Y-n; b2den=n;
    let yy=which===0?Y:y,T=n*n-Z*Z, qn=T*(which===0?n-yy:yy-n), qd=T*n+2n*Z*Z*yy;
    cnum=24n*(2n*qd*qd-qn*qn); cden=50n*qd*qd;
  }else{
    b1num=(n*n-z*z)*n; b1den=n*n*n+z*z*(2n*y-n);
    let yy=which===0?Y:y;
    b2num=yy*(2n*n-yy)*(which===0?n-y:Y-n); b2den=4n*n*n*n;
    yy=which===0?y:Y;
    let T=n*n-z*z,qn=T*(which===0?n-yy:yy-n), qd=T*n+2n*z*z*yy;
    cnum=16n*qd*qd+9n*qn*qn; cden=25n*qd*qd;
  }
  
let hn=phase(xkey(n,y,z),n,y,z),hd=S;
 total+=ceil(b1num*b2num*A_num*AH*(S-QL)*cnum*hn,b1den*b2den*A_den*S*cden*hd);
 }
 let den=(wick?6n:12n)*S*n*n, num=5n*total;
 return {n:n0,which,wick,sum:String(total),upper_num:String(num),upper_den:String(den),upper:Number(num)/Number(den)};
}
function runBare(n0,which){const n=BigInt(n0);let total=0n;
 for(let j=0n;j<n;j++)for(let i=0n;i<n;i++){
  let y=(which===0?0n:n)+j, Y=y+1n, z=i, Z=z+1n;
  let A_num=(2n*n-y)*n*n, A_den=A_num+z*z*y;
  let Aq=ceil(A_num*S*S,A_den), AH=isqrt(Aq); if(AH*AH<Aq)AH++;
  let Q_num=z*z*y,Q_den=(2n*n-y)*n*n+z*z*(2n*y-2n*n);
  let QL=isqrt((Q_num*S*S)/Q_den);
  let zz=2n*Y<n?Z:z;
  let b1num=Y*n*n, b1den=2n*(n*n*n+zz*zz*(2n*Y-n));
  let b2num=which===0?n-y:Y-n,b2den=n;
  let yy=which===0?y:Y, T=n*n-z*z, qn=T*(which===0?n-yy:yy-n),qd=T*n+2n*z*z*yy;
  
let hn=phase(xkey(n,y,z),n,y,z),hd=S;
 total+=ceil(b1num*b2num*A_num*AH*(S-QL)*(16n*qd*qd+9n*qn*qn)*hn,b1den*b2den*A_den*S*25n*qd*qd*hd);
 }
 let den=12n*S*n*n, num=5n*total;
 return {n:n0,which,sum:String(total),upper_num:String(num),upper_den:String(den),upper:Number(num)/Number(den)};
}
const upRoot=(a,b)=>{let q=ceil(a*S*S,b), z=isqrt(q);return z*z===q?z:z+1n};
const downRoot=(a,b)=>isqrt((a*S*S)/b);
function runMass(n0,which,wick){const n=BigInt(n0);let total=0n;
 for(let j=0n;j<n;j++)for(let i=0n;i<n;i++){
  let y=(which===0?0n:n)+j, Y=y+1n, z=i,Z=i+1n;
  let Q_num=z*z*y,Q_den=(2n*n-y)*n*n+z*z*(2n*y-2n*n);
  let QL=downRoot(Q_num,Q_den);
  let num=(S-QL)*(which===0?n-y:Y-n), den=S*n;
  let pU_num=(n*n-z*z)*n,pU_den=pU_num+2n*z*z*y;
  let pL_num=(n*n-Z*Z)*n,pL_den=pL_num+2n*Z*Z*Y;
  if(2n*Z<=n){
    let g=which===0?Y:y;
    let wnum=g*(2n*n-g),wden=4n*n*n;
    let dh=(2n*y<n?Z:z);
    let dnum=n*n*n+dh*dh*(2n*y-n), dden=n*n*n;
    num*=upRoot(n*n-z*z,n*n)*wnum*upRoot(wnum,wden)*dden*dden;
    den*=S*wden*S*dnum*dnum;
  }else{
    let pp=pL_den-pL_num, gy=2n*n-y;
    num*=upRoot(pU_num,pU_den)*pp*upRoot(pp,pL_den)*n**3n*gy*upRoot(gy,2n*n);
    den*=S*pL_den*S*8n*z**3n*2n*n*S;
  }
  if(wick){num*=4n*(pL_den-pL_num);den*=pL_den;}
  
let hn=phase(xkey(n,y,z),n,y,z),hd=S;
 total+=ceil(num*S*hn,den*hd);
 }
 let den=30n*S*n*n,num=64n*total;
 return {n:n0,which,wick,sum:String(total),upper_num:String(num),upper_den:String(den),upper:Number(num)/Number(den)};
}

function confirm(o,x){if(BigInt(o.upper_num)*1000000n>=x*BigInt(o.upper_den))throw Error("native integer cap");return o;}

const xkey=(n,y,z)=>String(n)+","+String(y)+","+String(z);
const phases=new Map();
function phase(key,n,y,z){
 if(phases.has(key))return phases.get(key);
 let Y=y+1n,Z=z+1n, sl=downRoot(z*z*y,(2n*n-y)*n*n+z*z*(2n*y-2n*n)), su=upRoot(Z*Z*Y,(2n*n-Y)*n*n+Z*Z*(2n*Y-2n*n));
 let total=0n, m=16n;
 for(let i=1n;i<=m;i++){
   let Xl=sl*(m-i)+S*i, Xu=su*(m-i)+S*i;
   let an=i*S*(i*S+(2n*m-i)*sl),ad=(S+sl)*Xl*Xl/S;
   // exact un-divided numerator and denominator for a= u[u+(2-u)s]/((1+s)X²).
   an*=S;ad=(S+sl)*Xl*Xl;
   let cA=ceil(an*upRoot(an,ad),ad);
   let pn=(n*n-z*z)*m*m*S*S,pd=n*n*m*m*S*S-z*z*Xu*Xu;
   let zn=pd-pn;
   let xl=downRoot(zn,pd),rad=downRoot(pn*zn,pd*pd);
   let aj=xl,sa=aj;
   for(let j=0n;j<12n;j++){aj=aj*zn*(2n*j+1n)**2n/(pd*(2n*j+2n)*(2n*j+3n));sa+=aj;}
   let P=S-7n*(sa+rad)/11n;
   // A second independent upper from the convex G chord already proved.
   let Ph=ceil(S*pn*(pd+pn)*(75n*pd-43n*zn),150n*pd**3n);
   if(Ph<P)P=Ph;
   total+=ceil(cA*P,S);
 }
 let out=ceil(total,m);phases.set(key,out);return out;
}

const buf=new DataView(new ArrayBuffer(8));
function up0(x){if(x===Infinity)return x;if(x===0)return Number.MIN_VALUE;buf.setFloat64(0,x);buf.setBigUint64(0,buf.getBigUint64(0)+(x>0?1n:-1n));return buf.getFloat64(0);}
const dn0=x=>-up0(-x), I=x=>[x,x], rat=(a,b)=>[dn0(a/b),up0(a/b)],
 A=(x,y)=>[dn0(x[0]+y[0]),up0(x[1]+y[1])],
 F=(x,y)=>[dn0(x[0]-y[1]),up0(x[1]-y[0])],
 M=(x,y)=>{let q=[x[0]*y[0],x[0]*y[1],x[1]*y[0],x[1]*y[1]];return[dn0(Math.min(...q)),up0(Math.max(...q))];},
 Q=(x,y)=>M(x,[dn0(1/y[1]),up0(1/y[0])]),
 sq=x=>[x[0]<=0&&x[1]>=0?0:dn0(Math.min(x[0]*x[0],x[1]*x[1])),up0(Math.max(x[0]*x[0],x[1]*x[1]))],
 rt=x=>{let a=x[0]<=0?0:dn0(Math.sqrt(x[0])),b=up0(Math.sqrt(x[1]));while(a>0&&up0(a*a)>x[0])a=dn0(a);while(dn0(b*b)<x[1])b=up0(b);return[a,b]},
 lo=x=>Math.max(0,x[0]);
const shapeCache=new Map(), hatCache=new Map();

const betaBins=[];
{
 const N=64n,D=10395n*N**11n; // integral polynomial denominator
 function FP(j){let T=0n;const cs=[1n,-4n,6n,-4n,1n];
  for(let i=0;i<5;i++){let e=BigInt(2*i+3);T+=cs[i]*(10395n/e)*j**e*N**(11n-e);}
  return T;
 }
 const den=FP(N);
 for(let j=0n;j<N;j++){
  let J=j+1n;
  const w=rat(Number(ceil(S*(FP(J)-FP(j)),den)),Number(S))[1];
  const c=sq(rat(Number(j),64))[0],u=F(I(1),sq(rat(Number(J),64)))[0];
  const wL=rat(Number(S*(FP(J)-FP(j))/den),Number(S))[0];betaBins.push([w,Math.max(0,c),Math.max(0,u),Math.max(0,wL),sq(rat(Number(J),64))[1],F(I(1),sq(rat(Number(j),64)))[1]]);
 }
}
const earCache=new Map();
function recEarOverA(v,amin){
 const base=2**(-20);
 if(v>=1||amin<base)return Infinity;
 let b=base,log=-20;while(2*b<=amin){b*=2;log++;}
 let k=Math.max(0,Math.min(31,Math.floor(32*(amin/b-1))));
 let a=b*(1+k/32);while(a>amin){k--;a=b*(1+k/32);}
 let key=[v,log,k].join(',');if(earCache.has(key))return earCache.get(key);
 let sp=A(I(1),I(v)),sm=F(I(1),I(v)),sum=0;
 for(let [w0,c,u0] of betaBins){
  let d=lo(M(I(a),I(u0))), val=0;
  if(d===0){
   if(c===0||sm[0]<=0)return Infinity;
   val=Q(F(Q(I(1),sq(sm)),Q(I(1),sq(sp))),M(I(2),M(I(c),rt(I(c)))))[1];
  }else{
   let P=x=>Q(x,M(I(d),rt(A(M(I(c),sq(x)),I(d)))));
   val=Math.max(0,F(P(sp),P(sm))[1]);
  }
  sum=up0(sum+up0(w0*val));
 }
 sum=up0(sum*rat(1024,3465)[1]);earCache.set(key,sum);return sum;
}

const krCache = new Map();
function recWickOverA(v,amax){
 if(v<=0||amax<=0)return 0;
 let b=2**(-20),log=-20;while(2*b<=amax){b*=2;log++;}
 let k=Math.max(0,Math.min(32,Math.ceil(32*(amax/b-1))));
 let a=b*(1+k/32);while(a<amax){k++;a=b*(1+k/32);}
 let key=[v,log,k].join(',');if(krCache.has(key))return krCache.get(key);
 let sp=A(I(1),I(v)),sm=F(I(1),I(v)),sum=0;
 for(let [w0,c,u0,wL,cU,uU] of betaBins){
  let d=I(M(I(a),I(uU))[1]),cc=I(cU);if(d[0]<=0)continue;
  let prim=x=>{let D=A(M(cc,sq(x)),d);let nr=M(x,A(M(I(3),d),M(I(2),M(cc,sq(x)))));let dr=M(I(3),M(sq(d),M(D,rt(D))));return Q(nr,dr);};
  let dv=Math.max(0,F(prim(sp),prim(sm))[0]);
  sum=dn0(sum+dn0(dn0(wL*u0)*dv));
 }
 sum=Math.max(0,dn0(sum*rat(1024,3465)[0]));
 krCache.set(key,sum);return sum;
}
const nativeLoCache=new Map();
function nativeLo(z,Z,y,Y,n){
 const key=[z,Z,y,Y,n].join(',');if(nativeLoCache.has(key))return nativeLoCache.get(key);
 const zz=[rat(Number(z),Number(n))[0],rat(Number(Z),Number(n))[1]],
 yy=[Math.max(0,rat(Number(y),Number(2n*n))[0]),Math.min(1,rat(Number(Y),Number(2n*n))[1])],
 l=sq(zz),t=F(I(1),l),oneY=F(I(1),yy),D=A(M(t,oneY),M(l,yy));
 if(t[0]<=0||D[0]<=0||yy[0]<=0||oneY[0]<=0){nativeLoCache.set(key,0n);return 0n;}
 const ss=rt(Q(M(l,yy),D)),R=Q(oneY,F(I(1),M(t,yy)));let sum=0;
 for(let j=1;j<24;j++){
   let u=[rat(j,24)[0],rat(j+1,24)[1]],X=A(ss,M(F(I(1),ss),u));
   let A0=Q(M(u,A(u,M(F(I(2),u),ss))),M(A(I(1),ss),sq(X)));
   let xi=Math.min(1,Math.max(0,Q(t,I(F(I(1),M(l,sq(X)))[1]))[0]));
   let pow=I(1),co=I(1),acc=I(0);
   for(let k=0;k<10;k++){
     acc=A(acc,M(M(pow,co),rat(3,2*k+3)));
     pow=M(pow,I(xi));co=M(co,rat(2*k+1,2*k+2));
   }
   let pp=M(rat(14,33),M(M(I(xi),rt(I(xi))),acc))[0];
   let dd=M(M(A0,rt(A0)),I(pp))[0];
   sum=dn0(sum+Math.max(0,dd));
 }
 const pref=Q(M(rat(5,6),M(yy,M(sq(oneY),rt(R)))),M(D,A(I(1),ss)))[0];
 let val=BigInt(Math.max(0,Math.floor(dn0(dn0(pref*sum/24)*Number(S)))));
 nativeLoCache.set(key,val);return val;
}

const directBeta=[];
{const M=16n;
 function P(j){let t=0n,k=[1n,-3n,3n,-1n];for(let i=0;i<4;i++){let e=BigInt(2*i+3);t+=k[i]*(315n/e)*j**e*M**(9n-e);}return t;}
 let den=P(M);
 for(let j=0n;j<M;j++){let a=Number(j)/16,b=Number(j+1n)/16,num=P(j+1n)-P(j);
  directBeta.push([1-b*b,1-a*a,rat(Number(S*num/den),Number(S))[0],rat(Number(ceil(S*num,den)),Number(S))[1]]);}
}
function directJoint(vv,B,k,root){
 let total=0;
 for(let sign of [1,-1]){
 let W=sign>0?A(I(1),vv):F(I(1),vv);W=[Math.max(0,W[0]),Math.max(0,W[1])];
 const W2=sq(W);
 for(let [u0,u1,p0,p1] of directBeta){
  const d0=M(I(u0),k),d1=M(I(u1),k),dA=A(d0,M(I(1-u0),W2)),dB=A(d1,M(I(1-u1),W2)),D=[Math.min(dA[0],dB[0]),Math.max(dA[1],dB[1])];
  if(D[0]<=0||k[0]<=0)return Infinity;
  const mark=F(F(I(1),Q(M(I(2),I(Math.max(0,B[0]))),I(k[1]))),Q(M(I(Math.max(0,B[0])),I(u0)),I(D[1])))[1];
  const val=M(Q(W,M(k,rt(D))),I(mark))[1];
  total=up0(total+up0(val*(val<0?p0:p1)));
 }}
 const out=M(M(I(total),root),total<0?rat(7*128,22*315):rat(8*128,25*315))[1];
 return out;
}

function angleRows(z,Z,y,Y,n,m,mode){
 const key=[z,y,n,m,mode].join(',');if(shapeCache.has(key))return shapeCache.get(key);
 const zz=[rat(Number(z),Number(n))[0],rat(Number(Z),Number(n))[1]],
 yy=[rat(Number(y),Number(2n*n))[0],rat(Number(Y),Number(2n*n))[1]],
 l=sq(zz),t=F(I(1),l),c0=F(I(1),M(I(2),yy)),cc=y<n?c0:F(I(0),c0);
 if(t[0]<=0){shapeCache.set(key,null);return null;}
 let B=M(I(4),Q(M(l,yy),t)),be=A(I(1),B),G=A(B,M(I(4),M(yy,F(I(1),yy))));
 const root=rt(G),u=[];
 for(let j=0;j<m;j++){
  const vv=[rat(j,m)[0],rat(j+1,m)[1]],v2=sq(vv), cv=M(M(I(2),cc),vv);
  for(let rec=0;rec<2;rec++){
   if((rec&&4*(j+1)<=3*m)||(!rec&&16*(j+1)<=3*m)){u.push(0);continue;}
   const a=rec?A(I(1),M(be,v2)):A(be,v2),af=rec?v2:I(1);let tot=0;
   for(let sig=0;sig<2;sig++){
    let k=sig?A(a,cv):F(a,cv);
    if(k[0]<=0){shapeCache.set(key,null);return null;}
    let bare=Q(M(rat(8,25),root),I(k[0]))[1];
    let sk=I(rt(k)[0]),ear=rec?vv[1]:Math.min(2,Q(rat(55,56),sk)[1],M(rat(256,3465),A(I(3),Q(I(8),sk)))[1]);
    if(rec&&vv[1]<1){let ss=sq(F(I(1),vv)),mm=Math.min(ss[0],k[0]);if(mm>0){
       let mr=M(I(mm),rt(I(mm)))[0];ear=Math.min(ear,M(rat(2048,3465),Q(M(vv,I(k[1])),I(mr)))[1]);}}
    
    if(rec&&vv[1]<1){let d=sq(F(I(1),v2)); if(d[0]>0){
      let Ch=A(M(rat(3,13),Q(I(k[1]),I(d[0]))),Q(rat(10,13),sk));
      ear=Math.min(ear,M(M(rat(2048,3465),vv),Ch)[1]); }}
    let frac=1;
    if(mode===0){
      let ap=sq(A(I(1),vv))[1],rr;
      if(rec){rr=Q(M(M(rat(21,10),B),v2),I(Math.max(k[1],ap)))[0];}
      else {let add=M(rat(7,20),I(Math.min(1,Q(I(k[0]),I(ap))[0])))[0];rr=Q(M(M(I(2),B),A(I(1),I(add))),I(k[1]))[0];}
      frac=Math.min(1,up0(1-Math.max(0,rr)));
    }
    if(mode===1){let rr=Q(M(M(I(3),B),af),I(k[0]))[1];frac=Math.max(0,up0(rr-1));}
    
let comb=up0(bare*ear),res;
if(!rec&&mode===0&&frac<0){ const fLow=x=>{if(x<=0)return 0;let a0=Q(I(k[1]),I(dn0(x*x))),D=A(rat(3,11),M(rat(8,11),a0));return Q(rat(128,315),rt(D))[0];}; const el=dn0(fLow(Math.max(1,dn0(1+vv[0])))+fLow(Math.max(0,dn0(1-vv[1])))); const cB=M(M(rat(7,22),I(root[0])),Q(I(1),I(k[1])))[0]; res=up0(frac*dn0(cB*Math.max(0,el))); }
if(rec){
 let w=recEarOverA(vv[1],k[0]);let sp=M(M(rat(8,25),root),I(w))[1];if(sp<comb)comb=sp;
 if(mode===0&&Number.isFinite(w)){
  let L=I(Math.max(0,vv[0])), U=M(I(2),M(B,sq(L))), kk=A(M(rat(1,5),A(I(1),M(rat(1,3),sq(L)))),M(rat(4,5),I(k[1])));
  let pp=M(sq(kk),rt(kk));
  let subtract=Q(M(M(M(rat(30720,45045),U),L),I(1)),I(pp[1]))[0];
  let ws=M(M(rat(3,2),U),I(recWickOverA(L[0],k[1])))[0]; if(ws>subtract)subtract=ws; 
  // F1(1)*(8/11)*(3/2)*2*(10/13) = 30720/45045.
  let del=up0(w-Math.max(0,subtract)), alt=del<0?up0(M(rat(7,22),root)[0]*del):M(M(rat(8,25),root),I(del))[1];
  res=frac<0?alt:Math.min(up0(comb*frac),alt);
 }
}
let cap=res??up0(comb*Math.max(0,frac));if(!rec&&mode===0)cap=Math.min(cap,directJoint(vv,B,k,root));tot=up0(tot+cap);
   }
   u.push(tot);
  }
 }
 shapeCache.set(key,u);return u;
}

const ES=10n**24n,Epow=24n,EN=2n**Epow;
function ecut(x,y,upper){let a=x*x,b=y*y;
 if(!upper&&a>=EN*b)return 0n;
 let k=upper?ceil(ES*EN*b,EN*b+a):ES*(EN*b-a)/(EN*b);
 for(let n=0n;n<Epow;n++)k=upper?ceil(k*k,ES):k*k/ES;
 return k;
}
function hats(m,dn,dd,mode){const key=[m,dn,dd,mode].join(',');if(hatCache.has(key))return hatCache.get(key);
 const out=[], n=BigInt(m);
 function weight(a,b,c,d){
  let z;if(d>0n&&10n*c<=7n*d)z=ceil(S*dd*c*ecut(c,d,true),d*dn*ES);
  else if(100n*a>=71n*b)z=ceil(S*dd*a*ecut(a,b,true),b*dn*ES);
  else z=ceil(S*43n*dd,100n*dn);
  return rat(Number(z),Number(S))[1];
 }
 for(let j=0n;j<n;j++){let J=j+1n;out.push(16n*J<=3n*n?0:weight(dn*n,dd*J,dn*n,dd*j),8n*J<=(mode?4n:6n)*n?0:weight(dn*j,dd*n,dn*J,dd*n));}
 hatCache.set(key,out);return out;}

function lowerH(m,dn,dd,mode){let key=["l",m,dn,dd,mode].join(',');if(hatCache.has(key))return hatCache.get(key);let n=BigInt(m),out=[];
 for(let j=0n;j<n;j++){let J=j+1n;
 let direct=16n*J<=3n*n||j===0n?0n:S*n*ecut(dn*n,dd*j,false)/(J*ES);
 let rec=8n*J<=(mode?4n:6n)*n?0n:S*j*ecut(dn*J,dd*n,false)/(n*ES);
 out.push(Math.max(0,rat(Number(direct),Number(S))[0]),Math.max(0,rat(Number(rec),Number(S))[0]));
 }hatCache.set(key,out);return out;}
function angle(z,Z,y,Y,n,m,dn,dd,mode,hn,hd){
 const u=angleRows(z,Z,y,Y,n,m,mode);if(!u)return Infinity;
 const h=hats(m,dn,dd,mode),l=lowerH(m,hn,hd,mode);let v=0;
 for(let j=0;j<u.length;j++)v=up0(v+up0(u[j]*(u[j]<0?l[j]:h[j])));
 return up0(v/m);
}
function runK(n0,mode,dn,dd,m,hn,hd){
 const n=BigInt(n0); let tot=0n;
 function D(j,y){return (n*n-j*j)*(2n*n-y)+j*j*y;}
 for(let z=0n;z<n;z++)for(let y=0n;y<2n*n;y++){
  const Z=z+1n,Y=y+1n;
  let cand=[D(z,y),D(Z,y),D(z,Y),D(Z,Y)], Dlo=cand.reduce((a,b)=>a<b?a:b);
  let triv=ceil((2n*n-y)*S,2n*n);
  if(Dlo===0n){tot+=ceil(2n*triv*43n*dd,100n*dn);continue;}
  let Rn=(2n*n-y)*n*n,Rd=Rn+z*z*y,slo=downRoot(z*z*y,D(z,y));
  let RR=upRoot(Rn,Rd),ph=phase(xkey(n,y,z),n,y,z);
  let a=ceil(Y*(2n*n-y)**2n*RR*ph,4n*Dlo*(S+slo));
  let h=a<triv?a:triv,T=n*n-z*z;
 let fallback=ceil(2n*S*43n*dd,100n*dn);
 let u=angle(z,Z,y,Y,n,m,dn,dd,mode,hn,hd);if(u<0){let kl=nativeLo(z,Z,y,Y,n);tot+=kl*BigInt(Math.ceil(up0(Number(S)*u)))/S;continue;}let uu=Number.isFinite(u)&&u<Number(fallback)/Number(S)?BigInt(Math.ceil(up0(Number(S)*u))):fallback;tot+=ceil(h*(uu<fallback?uu:fallback),S);
 }
 return [5n*tot,12n*n*n*S];
}
let arc=new Map();
function recHi(j,n,N=192){
 const key=[j,n].join(',');if(arc.has(key))return arc.get(key);
 const loV=Number(j)/Number(n);if(loV<.25)return 0n;
 const r=[rat(Number(j),Number(n))[0],rat(Number(j+1n),Number(n))[1]];
 const sm=F(I(1),I(r[0])),sp=A(I(1),I(r[0])),c=rat(3,13);let full=0;
 for(let k=0;k<N;k++){
  const q=[rat(k,N)[0],rat(k+1,N)[1]],q2=sq(q);
  const mass=M(A(I(1),q2),rt(F(I(1),q2)))[0],rf=M(M(I(2),q),r),b0=A(I(1),sq(r));
  for(let sig=0;sig<2;sig++){
   let b=sig?A(b0,rf):F(b0,rf), d=I(M(rat(10,13),I(b[1]))[1]);
   let p=x=>Q(x,M(d,rt(A(M(c,sq(x)),d))));
   let diff=Math.max(0,F(p(sp),p(sm))[0]);full=dn0(full+dn0(Math.max(0,mass)*diff));
  }
 }
 let coeff=rat(5*128*8*7,48*315*11*22*N)[0]; // 1/pi > 7/22
 let e=BigInt(Math.max(0,Math.floor(dn0(dn0(full*coeff)*Number(S)))));
 arc.set(key,e);return e;
}

function active(n,dn,dd,mode){
 let a=0n;


 function w(X,Y){return S*ecut(X,Y,false)/ES;}

 for(let j=0n;j<n;j++){
  const J=j+1n, A=2n*n*n-J*J, B=13n*n*n+11n*J*J, C=13n*n*n, root=upRoot(B,C);
  let du=(10n*A*S)/(189n*2n*n*n);
  let Q=5n*n*n+j*j, dx=11n*n*n*Q, dp=3n*(n+J)**2n*Q+40n*n**4n, dm=3n*(n-j)**2n*Q+40n*n**4n;
  let Bp=upRoot(dp,dx),Bm=upRoot(dm,dx);
  let d2=(5n*128n*Q*S*S*(n+j))/(384n*315n*n**3n*Bp)+(5n*128n*Q*S*S*(n-J))/(384n*315n*n**3n*Bm);
  if(d2>du)du=d2;
  let re=(80n*j*C*S*S)/(2079n*n*B*root);let ih=recHi(j,n);if(ih>re)re=ih;
  if(16n*j>=3n*n)a+=du*n*w(dn*n,dd*j)/(J*S);
 if(8n*j>=(mode?4n:6n)*n)a+=re*j*w(dn*J,dd*n)/(n*S);
 }
 return [a,S*n];
}


if(43n**2n*2n*271n<=100n**2n*100n)throw Error("global maximum");

function compact(dn,dd){let a=0n,n=256n;for(let j=1n;j<=48n-1n;j++){let hi=j+1n;
 a+=S*ecut(dn*n,dd*j,false)/(ES*hi);
}return a;}

function tail(dn,dd,mode){
 const rows=mode?[[0n,32n,144n]]:[[8n,29n,20n],[29n,40n,390n],[40n,48n,140n]];
 let n=64n,sum=0n;
 for(let [a,b,c] of rows)sum+= c*(b**3n-a**3n)*ecut(dn*b,dd*n,false)*S/(10000n*3n*n**3n*ES*10n);
 return sum;
}
for(let mode=0;mode===0;mode++){
 let l=1410;
 for(let j=0;j<100&&l<1451;j++){
  let ok=false, gap0;
  for(let w of [250,100,50,20,10,5,2,1]){let h=Math.min(l+w,1451);let [a,ad]=active(1024n,BigInt(h),1000n,mode),[m,md]=runK(64,mode,BigInt(l),1000n,64,BigInt(h),1000n),
   b=compact(BigInt(h),1000n),t=tail(BigInt(h),1000n,mode);
   let den=ad*md*S*10000n,num=a*md*S*10000n-2n*m*ad*S*10000n+ad*md*(134n*b+10000n*t);
   gap0=Number(num*10n**12n/den)/1e12;
   if(num*1000000n>den){console.log([mode,l,h,gap0,...([a,ad,m,md,b,t].map(String))]);l=h;ok=true;break;}
  }if(!ok)throw Error('quartic exterior gap '+l);
 }
}

console.log("Directed quartic exterior Gaussian interval 1410/1000–1451/1000 checked.");
