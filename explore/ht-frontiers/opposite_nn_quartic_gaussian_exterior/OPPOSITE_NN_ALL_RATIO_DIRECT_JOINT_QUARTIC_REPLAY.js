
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



const betD=[];
{const M=4096n;function F(j){let t=0n,cs=[1n,-3n,3n,-1n];for(let i=0;i<4;i++){let e=BigInt(2*i+3);t+=cs[i]*(315n/e)*j**e*M**(9n-e);}return t;}let den=F(M);for(let j=0n;j<16n;j++){let k=256n*j,h=k+256n;if(h===M)h=M-1n;let a=Number(k)/4096,b=Number(h)/4096,w=F(h)-F(k);betD.push([1-b*b,1-a*a,rat(Number(S*w/den),Number(S))[0],rat(Number(ceil(S*w,den)),Number(S))[1]]);}}

function jointRay(z,Z,y,Y,n,N,mode){
 let zz=[Math.max(0,rat(Number(z),Number(n))[0]),rat(Number(Z),Number(n))[1]],yy=[Math.max(0,rat(Number(y),Number(2n*n))[0]),Math.min(1,rat(Number(Y),Number(2n*n))[1])],l=sq(zz),t=F(I(1),l);
 if(!(t[0]>0))throw Error("retained t");
 let B=M(I(4),Q(M(l,yy),t)),c=rt(sq(F(I(1),M(I(2),yy))));c[1]=Math.min(1,c[1]);c[0]=Math.max(0,c[0]);B[0]=Math.max(0,B[0]);let g=rt(A(B,F(I(1),sq(c))));
 let vals=[];
 for(let j=3*N/16;j<N;j++){
  let v=[j/N,(j+1)/N],xm=F(I(1),v),xp=A(I(1),v),total=0;
  xm[0]=Math.max(0,xm[0]);
  for(let sig=0;sig<2;sig++){
   let q=sig?A(I(1),c):F(I(1),c),k=A(A(B,sq(xm)),M(M(I(2),v),q));
   if(!(k[0]>0))throw Error("direct retained k");
   for(let W of [xm,xp]){let W2=sq(W);
    for(let [u0,u1,p0,p1] of betD){
     let d=u=>A(M(I(u),k),M(I(1-u),W2)),p=d(u0),r=d(u1),D=[Math.min(p[0],r[0]),Math.max(p[1],r[1])];
     if(!(D[0]>0))throw Error("direct retained D");
     let cf=F(F(I(1),Q(M(I(2),B),k)),Q(M(B,[u0,u1]),D)),mark=mode?Math.min(2,-cf[0]):Math.min(1,cf[1]);
     let U=M(Q(W,M(k,rt(D))),I(mark))[1];
     total=up0(total+up0(U*(U<0?p0:p1)));
   }}
  }
  vals.push(M(M(I(total),g),total<0?rat(7*128,22*315):rat(8*128,25*315))[1]);
 }
 return vals;
}
function runPoint(n0,N,mode){
 const n=2n**42n, C=BigInt(n0);let zz=[];for(let j=0n;j<C;j++)zz.push(j*n/C);for(let k=0; k<=42-Math.log2(n0);k++)zz.push(n-(n/C)/(2n**BigInt(k)));let tot=Array(13*N/16).fill(0n);
 function D(j,y){return (n*n-j*j)*(2n*n-y)+j*j*y;}
 let yv=[];for(let k=24-Math.log2(n0);k>=1;k--)yv.push(n/C/(2n**BigInt(k)));for(let i=1n;i<2n*C;i++)yv.push(i*n/C);for(let k=1;k<=24-Math.log2(n0);k++)yv.push(2n*n-n/C/(2n**BigInt(k)));
 for(let iz=0;iz<zz.length-1;iz++)for(let iy=0;iy<yv.length-1;iy++){
   const z=zz[iz],Z=zz[iz+1],y=yv[iy],Y=yv[iy+1];
   let cand=[D(z,y),D(Z,y),D(z,Y),D(Z,Y)], Dlo=cand.reduce((a,b)=>a<b?a:b);
   let h=ceil((2n*n-y)*S,2n*n);
   if(Dlo>0n){
    let Rn=(2n*n-y)*n*n,Rd=Rn+z*z*y,slo=downRoot(z*z*y,D(z,y));
    let RR=upRoot(Rn,Rd),ph=phase([n,y,z,Y,Z].join(','),n,y,z,Y,Z);
    let a=ceil(Y*(2n*n-y)**2n*RR*ph,4n*Dlo*(S+slo));if(a<h)h=a;
   }

 const us=jointRay(z,Z,y,Y,n,N,mode);let lo0;
 for(let j=0;j<us.length;j++){let u=us[j],x=BigInt(Math.ceil(up0(Number(S)*u)));
  if(u<0&&lo0===undefined){try{lo0=nativeLo(z,Z,y,Y,n);}catch{lo0=0n;}} let val=u<0?lo0*x/S:ceil(h*x,S);
  tot[j]+=val*(Z-z)*(Y-y);
 }
 }
 return [tot.map(x=>5n*x),12n*n*n*S];}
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
function active(n,dn,dd){
 let a=0n;


 function w(X,Y){if(2n*X>=Y)return 0n;return S*(Y-2n*X)*(Y-X)/(Y*Y);}

 for(let j=0n;j<n;j++){
  const J=j+1n, A=2n*n*n-J*J, B=13n*n*n+11n*J*J, C=13n*n*n, root=upRoot(B,C);
  let du=(10n*A*S)/(189n*2n*n*n);
  let Q=5n*n*n+j*j, dx=11n*n*n*Q, dp=3n*(n+J)**2n*Q+40n*n**4n, dm=3n*(n-j)**2n*Q+40n*n**4n;
  let Bp=upRoot(dp,dx),Bm=upRoot(dm,dx);
  let d2=(5n*128n*Q*S*S*(n+j))/(384n*315n*n**3n*Bp)+(5n*128n*Q*S*S*(n-J))/(384n*315n*n**3n*Bm);
  if(d2>du)du=d2;
  let re=(80n*j*C*S*S)/(2079n*n*B*root);let ih=recHi(j,n);if(ih>re)re=ih;
  if(j>0n)a+=du*n*w(dn*n,dd*j)/(J*S);
 a+=re*recVol(j,n,dn,dd,false)/S;
 }
 return [a,S*n];
}



const R=(a,b=1n)=>[BigInt(a),BigInt(b)];
const add=(a,b)=>[a[0]*b[1]+b[0]*a[1],a[1]*b[1]];
const neg=a=>[-a[0],a[1]];
const mul=(a,b)=>[a[0]*b[0],a[1]*b[1]];
const div=(a,b)=>mul(a,[b[1],b[0]]);
const cmp=(a,b)=>a[0]*b[1]-b[0]*a[1];
const pow=(a,n)=>[a[0]**BigInt(n),a[1]**BigInt(n)];
const ch=(n,k)=>{let p=1n;for(let j=0;j<k;j++)p=p*BigInt(n-j)/BigInt(j+1);return R(p);};
const poch=(a,n)=>{let x=R(1);for(let j=0;j<n;j++)x=mul(x,add(a,R(j)));return x;};
const beta=(i,j)=>div(mul(poch(R(5),i),poch(R(3,2),j)),poch(R(13,2),i+j));
const qpow=i=>mul(R(4,5),add(div(poch(R(1,2),i),poch(R(2),i)),div(poch(R(1,2),i+1),poch(R(2),i+1))));
function LM(n,j){let out=R(0);for(let k=0;k<=n;k++)for(let i=0;i<=j;i++)out=add(out,mul(mul(mul(mul(mul(pow(R(4),n),ch(2*n,2*k)),ch(j,i)),beta(2*k+j-i,2*n-2*k+i)),qpow(k)),R(1,2*(n-k+i)+1)));return out;}
const l=[R(84,100),R(143,100),R(310,100)],b=[R(88,100),R(90,100),R(91,100)];
const P=Array.from({length:8},()=>R(0));P[0]=R(-33,26);
for(let n=1;n<=3;n++){
 if(cmp(LM(n,0),l[n-1])<=0n||cmp(div(LM(n,1),LM(n,0)),b[n-1])>=0n)throw Error("active moments");
 let row=mul(div(poch(R(3,2),2*n),poch(R(1),2*n)),l[n-1]);
 for(let j=0;j<=5;j++){let k=n-1+j;P[k]=add(P[k],row);row=mul(row,mul(neg(b[n-1]),R(3+4*n+2*j,2*(j+1))));}
}
for(let i=0;i<=7;i++){let z=R(0);for(let j=0;j<=i;j++)z=add(z,mul(P[j],mul(pow(R(19,100),j),div(ch(i,j),ch(7,j)))));if(cmp(z,R(13,1000))<=0n)throw Error("positive Bernstein");}
function uMoment(j){return mul(R(1,2**(j+1)),add(add(R(1,j+1),R(-3,2*(j+2))),R(1,2*(j+3))));}
function activePoly(s){let out=div(uMoment(2),pow(s,3));for(let j=0;j<P.length;j++)out=add(out,div(mul(P[j],uMoment(4+2*j)),pow(s,5+2*j)));return mul(R(80,2079),out);}


function bernLo(X,Y){let B=Array.from({length:8},()=>R(0)), d=add(Y,neg(X));
 for(let j=0;j<=7;j++)for(let k=0;k<=j;k++)B[k]=add(B[k],mul(P[j],mul(ch(j,k),mul(pow(X,j-k),pow(d,k)))));
 let m=null;for(let i=0;i<=7;i++){let c=R(0);for(let k=0;k<=i;k++)c=add(c,mul(B[k],div(ch(i,k),ch(7,k))));if(m===null||cmp(c,m)<0n)m=c;}return m;
}

function activeTight(l,h){
 function f(x,p){let root=upRoot(x[0],x[1]);return div(R(S,root),pow(x,p));}
 let acc=add(f(add(R(1),mul(R(11,13),h)),1),R(-1));
 for(let n=1;n<=8;n++){let m=LM(n,0), k=div(LM(n,1),m),c=mul(div(poch(R(3,2),2*n),poch(R(1),2*n)),m);
 let L=mul(pow(l,n),f(add(R(1),mul(k,l)),1+2*n)),H=mul(pow(h,n),f(add(R(1),mul(k,h)),1+2*n));
 acc=add(acc,mul(c,cmp(L,H)<0n?L:H));}
 return mul(R(80,2079),acc);
}


const actD=new Map();function activeD2(j,n){
 const key=String(j)+","+String(n);if(actD.has(key))return actD.get(key);
 let v0=rat(Number(j),Number(n))[0],v1=rat(Number(j+1n),Number(n))[1], sum=0;
 const N=96;
 for(let k=0;k<N;k++){
 let q=[rat(k,N)[0],rat(k+1,N)[1]],q2=sq(q);
 let wt=Math.max(0,M(A(I(1),q2),rt(F(I(1),q2)))[0]);
 for(let sig=0;sig<2;sig++){
 let b=sig?A(A(I(1),sq([v0,v1])),M(M(I(2),q),[v0,v1])):F(A(I(1),sq([v0,v1])),M(M(I(2),q),[v0,v1]));
 let bf=I(b[1]);let vPlus=F(A(I(1),I(v0)),I(0))[0],vMinus=F(I(1),I(v1))[0];
 let e=0;
 for(let ww of [vPlus,vMinus])if(ww>0){
  let Den=A(rat(3,11),M(rat(8,11),Q(bf,sq(I(ww)))));
  e=dn0(e+Q(rat(128,315),rt(Den))[0]);
 }
 sum=dn0(sum+M(I(wt),Q(I(Math.max(0,e)),bf))[0]);}}
 let c=rat(5*7,48*22*N)[0];
 let answer=BigInt(Math.max(0,Math.floor(dn0(dn0(c*sum)*Number(S)))));actD.set(key,answer);return answer;
}

for(let mode=0;mode===0;mode++){const [out,den]=runPoint(32,32,mode);for(let j=6;j<32;j++){let a=R(activeD2(BigInt(j),32n),S),q=add(R(2n*out[j-6],den),neg(a));if(cmp(q,R(-1322,100000))>=0n)throw Error('quartic direct pointwise margin '+j);console.log([mode,j,Number(q[0]*10n**12n/q[1])/1e12,String(out[j-6]),String(den)]);}}

if(36n*20000n**2n>=9n*49n*2n**25n || 8n*16n*50n>=14n*3n*157n || 100000n*(56n+100n)>=2n**44n)throw Error("direct omissions");
console.log("Quartic actual direct ratio < -.009 on [3/16,1].");
