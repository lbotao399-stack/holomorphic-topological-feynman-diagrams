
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
  
let hn=S*(3n*S+2n*QL),hd=3n*(S+QL)**2n;
let h2n=QL*(S+4n*QL)*S,h2d=60n*(S+QL)**3n;
let Rhid=(2n*n-Y)*n*n+Z*Z*Y,Rhin=Z*Z*Y;
let h3n=43n*z*z*(Rhid-Rhin)*QL*S,h3d=225n*n*n*Rhid*(S+QL)**2n;
hn=hn*h2d*h3d-h2n*hd*h3d-h3n*hd*h2d;hd=hd*h2d*h3d;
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
  
let hn=S*(3n*S+2n*QL),hd=3n*(S+QL)**2n;
let h2n=QL*(S+4n*QL)*S,h2d=60n*(S+QL)**3n;
let Rhid=(2n*n-Y)*n*n+Z*Z*Y,Rhin=Z*Z*Y;
let h3n=43n*z*z*(Rhid-Rhin)*QL*S,h3d=225n*n*n*Rhid*(S+QL)**2n;
hn=hn*h2d*h3d-h2n*hd*h3d-h3n*hd*h2d;hd=hd*h2d*h3d;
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
  
let hn=S*(3n*S+2n*QL),hd=3n*(S+QL)**2n;
let h2n=QL*(S+4n*QL)*S,h2d=60n*(S+QL)**3n;
let Rhid=(2n*n-Y)*n*n+Z*Z*Y,Rhin=Z*Z*Y;
let h3n=43n*z*z*(Rhid-Rhin)*QL*S,h3d=225n*n*n*Rhid*(S+QL)**2n;
hn=hn*h2d*h3d-h2n*hd*h3d-h3n*hd*h2d;hd=hd*h2d*h3d;
 total+=ceil(num*S*hn,den*hd);
 }
 let den=30n*S*n*n,num=64n*total;
 return {n:n0,which,wick,sum:String(total),upper_num:String(num),upper_den:String(den),upper:Number(num)/Number(den)};
}

function confirm(o,x){if(BigInt(o.upper_num)*1000000n>=x*BigInt(o.upper_den))throw Error("native integer cap");return o;}
const cBP=confirm(runC(256,0,0),8246n),cBN=confirm(runC(256,1,0),3138n),cWP=confirm(runC(256,0,1),5517n),cWN=confirm(runC(256,1,1),1388n);
const mBP=confirm(runBare(256,0),12849n),mBN=confirm(runBare(256,1),17597n);
const tBP=confirm(runMass(256,0,0),25953n),tBN=confirm(runMass(256,1,0),10393n),tWP=confirm(runMass(256,0,1),14999n),tWN=confirm(runMass(256,1,1),4610n);
const ga=(a,b)=>b?ga(b,a%b):a<0n?-a:a;
const f=(a,b=1n)=>{let d=ga(a,b);return[a/d,b/d];}, add=(a,b)=>f(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),mul=(a,b)=>f(a[0]*b[0],a[1]*b[1]),sub=(a,b)=>add(a,[-b[0],b[1]]),lt=(a,b)=>a[0]*b[1]<b[0]*a[1];
function Fcap(k){let F1=f(1n);for(let j=0n;j<4n;j++)F1=mul(F1,f(2n*(k+j),2n*(k+j)+1n));let p=f(1n),sum=f(1n);for(let j=1n;j<=24n;j++){p=mul(p,f(8n*(2n*j-1n)*(j+3n),9n*j*(2n*j+2n*k+7n)));sum=add(sum,p);}return mul(F1,mul(f(1n,2n),add(f(1n),add(sum,mul(f(8n),p)))));}
if(!lt(Fcap(2n),f(7104n,10000n))||!lt(Fcap(3n),f(7767n,10000n)))throw Error("Beta upper");
let log3=f(0n);for(let j=0n;j<9n;j++)log3=add(log3,f(2n,(2n*j+1n)*2n**(2n*j+1n)));log3=add(log3,f(8n,57n*2n**19n));
let H80=f(0n);for(let i=1n;i<=80n;i++)H80=add(H80,f(1n,i));
if(!lt(f(57n,100n),sub(H80,mul(f(4n),log3))))throw Error("Euler bound");
function moment(n){let p=n+1n;return mul(f(24n,5n),add(sub(f(1n,p*2n**p),f(3n,(p+1n)*2n**(p+1n))),f(2n,(p+2n)*2n**(p+2n))));}
let M2=moment(2n),M4=moment(4n),M6=moment(6n),M8=moment(8n),M10=moment(10n),ML=f(269n,12000n);

function loss(m,b,w,d){
 let MM=add(f(5n,126n),f(2n*m,1000000n));
 let C=add(mul(f(16n,9n),mul(f(7104n,10000n),add(f(5n,48n),f(2n*b,1000000n)))),mul(f(320n,81n),mul(f(7767n,10000n),f(2n*w,1000000n))));
 let atom=sub(MM,mul(f(1n,8n),C));
 if(!lt(f(0n),atom))throw Error("positive comparator");
 const inv=f(d[1],d[0]),scale=(x,k)=>mul(x,f(inv[0]**k,inv[1]**k));
 let m2=scale(M2,2n),m4=scale(M4,4n),m6=scale(M6,6n),m8=scale(M8,8n),m10=scale(M10,10n);
 let at=add(sub(add(sub(mul(f(4n),m2),mul(f(8n),m4)),mul(f(32n,3n),m6)),mul(f(32n,3n),m8)),mul(f(128n,15n),m10));
 let tail=add(sub(add(add(mul(add(f(43n,200n),f(2n*(d[0]-d[1]),d[0]+d[1])),m2),scale(ML,2n)),m4),mul(f(2n,3n),m6)),mul(f(4n,9n),m8));
 return add(mul(atom,at),mul(C,tail));
}
const minusGap=sub(f(5n,126n),f(2n*(8246n+1388n),1000000n)),plusGap=sub(f(5n,126n),f(2n*(3138n+5517n),1000000n));
const fracnum=x=>Number(x[0])/Number(x[1]);

const lm=loss(17597n+5517n,10393n,14999n,f(39n,50n));
const lp=loss(12849n+1388n,25953n,4610n,f(31n,50n));
if(!lt(lm,sub(minusGap,f(1n,10000n)))||!lt(lp,sub(plusGap,f(1n,10000n)))) throw Error("proof gap");
console.log([fracnum(minusGap),fracnum(lm),fracnum(plusGap),fracnum(lp)]);
