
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
function phase(key,n,y,z,Y,Z){
 if(phases.has(key))return phases.get(key);
 let sl=downRoot(z*z*y,(2n*n-y)*n*n+z*z*(2n*y-2n*n)), su=upRoot(Z*Z*Y,(2n*n-Y)*n*n+Z*Z*(2n*Y-2n*n));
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
   if(!rec||6*j>=5*m){u.push(0);continue;}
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
      frac=Math.min(1,Math.max(0,up0(1-Math.max(0,rr))));
    }
    if(mode===1){let rr=Q(M(M(I(3),B),af),I(k[0]))[1];frac=Math.max(0,up0(rr-1));}
    
let comb=up0(bare*ear),res;
if(rec){
 let w=recEarOverA(vv[1],k[0]);let sp=M(M(rat(8,25),root),I(w))[1];if(sp<comb)comb=sp;
 if(mode===0&&Number.isFinite(w)){
  let L=I(Math.max(0,vv[0])), U=M(I(2),M(B,sq(L))), kk=A(M(rat(1,5),A(I(1),M(rat(1,3),sq(L)))),M(rat(4,5),I(k[1])));
  let pp=M(sq(kk),rt(kk));
  let subtract=Q(M(M(M(rat(30720,45045),U),L),I(1)),I(pp[1]))[0];
  let ws=M(M(rat(3,2),U),I(recWickOverA(L[0],k[1])))[0]; if(ws>subtract)subtract=ws; 
  // F1(1)*(8/11)*(3/2)*2*(10/13) = 30720/45045.
  let del=up0(w-Math.max(0,subtract)), alt=del<0?up0(M(rat(7,22),root)[0]*del):M(M(rat(8,25),root),I(del))[1];
  res=Math.min(up0(comb*frac),alt);
 }
}
tot=up0(tot+(res??up0(comb*frac)));
   }
   u.push(tot);
  }
 }
 shapeCache.set(key,u);return u;
}

function hats(m, dn, dd){
 const k=[m,dn,dd].join(',');if(hatCache.has(k))return hatCache.get(k);
 const out=[], n=BigInt(m);
 function weight(a,b,c,d){ // lower x=a/b, upper x=c/d
   if(2n*a>=b)return 0;
   let z;
   if(1000n*c<=211n*d){z=ceil(S*dd*c*(d-2n*c)*(d-c),dn*d**3n);}
   else if(1000n*a>=212n*b){z=ceil(S*dd*a*(b-2n*a)*(b-a),dn*b**3n);}
   else z=ceil(S*97n*dd,1000n*dn);
   return rat(Number(z),Number(S))[1];
 }
 for(let j=0n;j<n;j++){const J=j+1n;
   out.push(weight(dn*n,dd*J,dn*n,dd*j),weight(dn*j,dd*n,dn*J,dd*n));
 }
 hatCache.set(k,out);return out;
}


function recVol(j,n,dn,dd,hi){
   function F(A,B){if(2n*dn*A>dd*B){A=dd;B=2n*dn;}
    let T=dd*B-dn*A;return[A*A*T*T,2n*dd*dd*B**4n];}
   let [a,b]=F(j,n),[p,q]=F(j+1n,n),z=S*n*(p*b-a*q),d=q*b;
   return hi?ceil(z,d):z/d;
}
function exactH(m,dn,dd,hi){
 const key=[hi?'Vhi':'Vlo',m,dn,dd].join(',');if(hatCache.has(key))return hatCache.get(key);
 const n=BigInt(m),arr=[];
 for(let j=0n;j<n;j++){let f=Number(recVol(j,n,dn,dd,hi));arr.push(0,rat(f,Number(S))[hi?1:0]);}
 hatCache.set(key,arr);return arr;
}
function angle(z,Z,y,Y,n,m,dn,dd,mode,hn,hd){
 const u=angleRows(z,Z,y,Y,n,m,mode);if(!u)return Infinity;
 const h=exactH(m,dn,dd,true),low=exactH(m,hn,hd,false);let v=0;
 for(let j=0;j<u.length;j++)v=up0(v+up0(u[j]*(u[j]<0?Math.max(0,low[j]):h[j])));
 return up0(v/m);
}


const eta=2**(-35),en=2**(-25),locals=new Map(),cachedRows=new Map();
function recWeight(j,N,dn,dd,isUpper){
 function F(A,B){if(2n*dn*A>dd*B){A=dd;B=2n*dn;}
  return[20n*dd**2n*B**2n*A**3n -45n*dd*B*dn*A**4n +24n*dn**2n*A**5n,60n*dd**2n*B**5n];}
 let [a,b]=F(BigInt(j),BigInt(N)),[p,q]=F(BigInt(j+1),BigInt(N)),z=S*(p*b-a*q),d=q*b;
 let w=isUpper?ceil(z,d):z/d;
 return rat(Number(w),Number(S))[isUpper?1:0];
}
function data(N,Nu,Nr,dn,dd,hn,hd){
 const key=[N,Nu,Nr,dn,dd,hn,hd].join(',');if(locals.has(key))return locals.get(key);
 const beta=[],M=BigInt(Nu);
 function FP(j){let T=0n;const cs=[1n,-4n,6n,-4n,1n];
  for(let i=0;i<5;i++){let e=BigInt(2*i+3);T+=cs[i]*(10395n/e)*j**e*M**(11n-e);}return T;}
 const den=FP(M);
 for(let j=0;j<Nu;j++){let a=j/Nu,b=(j+1)/Nu, n=FP(BigInt(j+1))-FP(BigInt(j));
  beta.push([1-b*b,1-a*a,rat(Number(S*n/den),Number(S))[0],rat(Number(ceil(S*n,den)),Number(S))[1]]);}
 const angles=[];
 for(let j=0;j<3*N/4;j++){
   let v0=j/N,v1=(j+1)/N,rs=[];
   let wL=recWeight(j,N,hn,hd,false),wU=recWeight(j,N,dn,dd,true);
   if(wU<=0)continue;
   for(let k=0;k<Nr;k++){let r0=-1+2*k/Nr,r1=-1+2*(k+1)/Nr;
    let pl=Math.min(v0*r0,v1*r0,v0*r1,v1*r1),ph=Math.max(v0*r0,v1*r0,v0*r1,v1*r1);
    rs.push([(1+pl)**2,(1+ph)**2]);}
   angles.push([v0,v1,rs,Math.max(0,wL),wU]);
 }
 let out=[beta,angles];locals.set(key,out);return out;
}
function guardSqrt(D){let t=Math.sqrt(D);if(Math.abs(t*t-D)>8e-16*D)throw Error('sqrt relative guard');return t;} function fastF(G,C){let D=G+C,t=Math.sqrt(D);if(Math.abs(t*t-D)>8e-16*D)throw Error("sqrt relative guard");return (G-2*C)/(D*D*t);}
function Fupper(a,b,zl,zh){
 let f=fastF(Math.max(a,Math.min(4*zl,b)),zl),g=fastF(Math.max(a,Math.min(4*zh,b)),zh);
 return Math.max(f,g)+eta;
}




const Ub=[];{const n=16n;
 function FP(j){let T=0n,cs=[1n,-5n,10n,-10n,5n,-1n];for(let i=0;i<6;i++){let e=BigInt(2*i+3);T+=cs[i]*(45045n/e)*j**e*n**(13n-e);}return T;}
 const den=FP(n);for(let j=0n;j<n;j++){let x=Number(j)/16,y=Number(j+1n)/16,w=FP(j+1n)-FP(j);Ub.push([1-y*y,1-x*x,rat(Number(S*w/den),Number(S))[0],rat(Number(ceil(S*w,den)),Number(S))[1]]);}
}
function Fc(g,c){let D=g+c,ss=Math.sqrt(D);if(Math.abs(ss*ss-D)>8e-16*D)throw Error("sq guard");return (g-4*c)/(D**3*ss);}

function sqG(x){let r=Math.sqrt(x);if(Math.abs(r*r-x)>8e-16*x)throw Error("root");return r;}
function pairPR(x,y){let a=sqG(x),b=sqG(y),m=x+a*b+y;return [(2/3)*m/(x*a*y*b*(a+b)),1/x+1/y-1/m];}
function angularDD(vl,vh,bL,bH,cL,cH,T,R){
 let lo=0,hi=0,eps=2**(-35),em=1-eps,ep=1+eps;
 let v=Math.max(vl,Math.min(vh,cH)),al=1+v*v-2*cH*v,ah=Math.max(1+vl*vl-2*cL*vl,1+vh*vh-2*cL*vh),bl=1+vl*vl+2*cL*vl,bh=1+vh*vh+2*cH*vh;
 for(let ri=0;ri<R;ri++){
   let r0=-1+2*ri/R,r1=r0+2/R,L0=Math.max(0,1+Math.min(vl*r0,vl*r1,vh*r0,vh*r1)),L1=1+Math.max(vl*r0,vl*r1,vh*r0,vh*r1);
   let l0=L0*L0,l1=L1*L1;
   for(let [u0,u1,p0,p1] of Ub){
    const C0=Math.max(0,dn0(bL*u0)),C1=up0(bH*u1);
    const dd=(a0,a1)=>{
      let q0=Math.min((1-u0)*l0+u0*a0,(1-u1)*l0+u1*a0)-eps;
      let q1=Math.max((1-u0)*l1+u0*a1,(1-u1)*l1+u1*a1)+eps;
      return [Math.max((1-vh)**2-eps,q0),q1];};
    let a=dd(al,ah),b=dd(bl,bh);
    if(!(a[0]>0&&b[0]>0))throw Error("nonpositive D");
    let [P0]=pairPR(a[1]+C1,b[1]+C1),[P1]=pairPR(a[0]+C0,b[0]+C0);P0*=em;P1*=ep;
    let R0=C0===0?0:em*C0*pairPR(a[1]+C0,b[1]+C0)[1],
        R1=C1===0?0:ep*C1*pairPR(a[0]+C1,b[0]+C1)[1];
    let s0=Math.max(-4,1-3*R1-3*eps),s1=Math.min(1,1-3*R0+3*eps);
    let ql=dn0(s0*(s0<0?P1:P0)),qh=up0(s1*(s1<0?P0:P1));
    lo=dn0(lo+dn0(ql*(ql<0?p1:p0)));hi=up0(hi+up0(qh*(qh<0?p0:p1)));
   }
 }
 return [dn0(lo/R),up0(hi/R)];
}
function point(n0,vl,vh,T,R){
 let n=2n**42n,C=BigInt(n0),zv=[];for(let j=0n;j<C;j++)zv.push(j*n/C);for(let k=0;k<=42-Math.log2(n0);k++)zv.push(n-(n/C)/(2n**BigInt(k)));
 let low=0n,high=0n;
 function D(z,y){return (n*n-z*z)*(2n*n-y)+z*z*y;}
 for(let iz=0;iz<zv.length-1;iz++)for(let jy=0n;jy<2n*C;jy++){
  let z=zv[iz],Z=zv[iz+1],y=jy*n/C,Y=(jy+1n)*n/C,vol=(Z-z)*(Y-y);
  let q=[D(z,y), D(Z,y), D(z,Y),D(Z,Y)],min=q.reduce((a,b)=>a<b?a:b);
  let hi=ceil((2n*n-y)*S,2n*n),lw;
  if(min>0n){let w=(2n*n-y)*n*n,r=w+z*z*y,p=phase([n,y,z,Y,Z].join(','),n,y,z,Y,Z),rr=upRoot(w,r),l=downRoot(z*z*y,D(z,y));let h=ceil(Y*(2n*n-y)**2n*rr*p,4n*min*(S+l));if(h<hi)hi=h;}
  let zl=rat(Number(z),Number(n))[0],zh=rat(Number(Z),Number(n))[1],yl=rat(Number(y),Number(2n*n))[0],yh=rat(Number(Y),Number(2n*n))[1];
  let l=sq([Math.max(0,zl),zh]),t=F(I(1),l);
  let qy=[Math.max(0,yl),Math.min(1,yh)],sc=F(I(1),M(I(2),qy)),b=M(I(4),Q(M(l,qy),t)),c=rt(sq(sc)),g=rt(A(b,F(I(1),sq(sc))));
  let ray=angularDD(vl,vh,Math.max(0,b[0]),b[1],c[0],Math.min(1,c[1]),T,R);
  let x=M(M(M(sc,g),ray),[rat(7*8192,22*3003)[0],rat(8*8192,25*3003)[1]]);
  for(let sign=0;sign<2;sign++){
   let ub=sign?-x[0]:x[1];
   if(!Number.isFinite(ub))throw Error("interval nonfinite");
   if(ub<0 && lw===undefined){try{lw=nativeLo(z,Z,y,Y,n);}catch{lw=0n;}}
   let i=BigInt(Math.ceil(up0(Number(S)*ub))), d=i<0n?lw*i/S:ceil(hi*i,S);
   if(sign)low+=d*vol;else high+=d*vol;
  }
 }
 return [5n*low,5n*high,12n*n*n*S];
}

function actSharp(vl,vh){
 let out=0,eps=2**(-35),N=96,R=32;
 for(let j=0;j<N;j++)for(let k=0;k<R;k++){
 let q0=j/N,q1=(j+1)/N,r0=-1+2*k/R,r1=r0+2/R,L=1+Math.max(vl*r0,vl*r1,vh*r0,vh*r1);
 let minus=Math.max(1+vl*vl-2*q0*vl,1+vh*vh-2*q0*vh),
     plus=1+vh*vh+2*q1*vh;
 let P=pairPR(.2*L*L+.8*minus+eps,.2*L*L+.8*plus+eps)[0]*(1-eps);
 let w=Math.max(0,q0*q0*Math.sqrt(1-q1*q1)-eps);
 out=dn0(out+dn0(P*w));
 }return BigInt(Math.max(0,Math.floor(dn0(out*(8192/3003)*(5/24)*(7/22)*Number(S)/(N*R)))-16));
}
function actDD(H,D){
 let b=3n*D*D-H*H,g=3n*D*D;
 let P=(3n*D*D+H*H)*b+6n*g*D*D,Q=9n*D*D*b;
 let u=upRoot(P,Q);
 return (5n*8n*128n*b*Q*S*S)/(48n*13n*231n*g*P*u);
}
if(2027025n*22n>=3n*1024n*2880n*7n)throw Error("tilted Beta moment");
let l=571;
for(let j=0;j<150&&l<811;j++){
 let ok=false,gg;
 for(let w of [50,30,20,10,5,2,1]){
 let h=Math.min(811,l+w);
 let [a,b,d]=point(32,l/1000,h/1000,1,16);
 let H=BigInt(h),D=1000n,E=actDD(H,D),E2=actSharp(l/1000,h/1000),r=a>b?a:b;
 if(E2>E)E=E2;
 let tailN=3n*(D**5n+3n*(D-H)**5n),tailD=2n**42n*(D-H)**5n;
 let g=E*d*tailD-2n*r*S*tailD-2n*tailN*S*d;
 gg=Number(g*10n**12n/(S*d*tailD))/1e12;
 if(1000n*g>S*d*tailD){console.log([l,h,gg,...([a,b,d,E,E2].map(String))]);l=h;ok=true;break;}
 }
 if(!ok)throw Error("uncovered DD precision slab "+l);
}

console.log("Both actual opposite DD direct ratios f(w)<-.001*w^2 on [.571,.811].");
