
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
   const a=rec?A(I(1),M(be,v2)):A(be,v2),af=rec?v2:I(1);let tot=0;
   for(let sig=0;sig<2;sig++){
    let k=sig?A(a,cv):F(a,cv);
    if(k[0]<=0){shapeCache.set(key,null);return null;}
    let bare=Q(M(rat(8,25),root),I(k[0]))[1];
    let sk=I(rt(k)[0]),ear=rec?vv[1]:Math.min(2,Q(rat(55,56),sk)[1],M(rat(256,3465),A(I(3),Q(I(8),sk)))[1]);
    if(rec&&vv[1]<1){let ss=sq(F(I(1),vv)),mm=Math.min(ss[0],k[0]);if(mm>0){
       let mr=M(I(mm),rt(I(mm)))[0];ear=Math.min(ear,M(rat(2048,3465),Q(M(vv,I(k[1])),I(mr)))[1]);}}
    let frac=1;
    if(mode===0&&!rec){let rr=Q(M(I(2),B),I(k[1]))[0];frac=Math.min(1,Math.max(0,up0(1-Math.max(0,rr))));}
    if(mode===1){let rr=Q(M(M(I(3),B),af),I(k[0]))[1];frac=Math.max(0,up0(rr-1));}
    tot=up0(tot+up0(up0(bare*ear)*frac));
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
function angle(z,Z,y,Y,n,m,dn,dd,mode){
 const u=angleRows(z,Z,y,Y,n,m,mode);if(!u)return Infinity;
 const h=hats(m,dn,dd,mode);let v=0;
 for(let j=0;j<u.length;j++)v=up0(v+up0(u[j]*h[j]));
 return up0(v/m);
}
function runK(n0,mode,dn,dd,m){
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
 let u=angle(z,Z,y,Y,n,m,dn,dd,mode);let uu=Number.isFinite(u)&&u<Number(fallback)/Number(S)?BigInt(Math.ceil(up0(Number(S)*u))):fallback;tot+=ceil(h*(uu<fallback?uu:fallback),S);
 }
 return [5n*tot,12n*n*n*S];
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
  let re=(80n*j*C*S*S)/(2079n*n*B*root);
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
 const rows=mode?[[0n,32n,144n]]:[[8n,29n,2n],[29n,40n,39n],[40n,48n,14n]];
 let n=64n,sum=0n;
 for(let [a,b,c] of rows)sum+= c*(b**3n-a**3n)*ecut(dn*b,dd*n,false)*S/(10000n*3n*n**3n*ES);
 return sum;
}
for(let mode=1;mode<=1;mode++){
 let l=1730;
 for(let j=0;j<100&&l<1948;j++){
  let ok=false, gap0;
  for(let w of [250,100,50,20,10,5,2,1]){let h=Math.min(l+w,1948);let [a,ad]=active(1024n,BigInt(h),1000n,mode),[m,md]=runK(64,mode,BigInt(l),1000n,64),
   b=compact(BigInt(h),1000n),t=cubicTailTight(BigInt(h),1000n);
   let den=ad*md*S*10000n,num=a*md*S*10000n-2n*m*ad*S*10000n+ad*md*(134n*b+10000n*t);
   gap0=Number(num*10n**12n/den)/1e12;
   if(num*1000000n>den){console.log([mode,l,h,gap0,...([a,ad,m,md,b,t].map(String))]);l=h;ok=true;break;}
  }if(!ok)throw Error('cubic exterior gap '+l);
 }
}

function cubicTailTight(dn,dd){
 const m=[725n,1505n,2166n,2823n,3519n,4255n,4998n,5624n,5896n,5994n],n=80n;
 let total=0n;for(let i=0n;i<10n;i++){
  let j=i+1n,P=13n*400n+11n*j*j,Q=13n*400n,rr=upRoot(P,Q);
  let c=80n*Q*S*S/(2079n*P*rr)-2n*(m[Number(i)]*S/1000000n+S/8000n);
  if(c<=0n)throw Error("inconsistent ratio cap");
  for(let k=4n*i;k<4n*j;k++){let b=k+1n;total+=c*(b**3n-k**3n)*ecut(dn*b,dd*n,false)/(3n*n**3n*ES);}
 }return total;
}
console.log("Cubic original exterior Gaussian directed extension [1.73,1.948].");
