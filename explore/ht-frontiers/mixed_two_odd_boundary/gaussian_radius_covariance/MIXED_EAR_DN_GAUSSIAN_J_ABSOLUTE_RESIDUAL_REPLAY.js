{
const K=1n<<40n,o=K,z=0n,N=16,NX=16;
const min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b;
function fl(a,b){return a>=0n?a/b:-((-a+b-1n)/b)}
function ce(a,b){return -fl(-a,b)}
const ml=(a,b)=>fl(a*b,K),mh=(a,b)=>ce(a*b,K),dl=(a,b)=>fl(a*K,b),dh=(a,b)=>ce(a*K,b);
function isq(n){if(!n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2)),y;while((y=(x+n/x)/2n)<x)x=y;return x}
const sqlo=x=>isq(x*K),sqhi=x=>isq(x*K)+1n;
const fmin=-K/8n,piL=fl(314159n*K,100000n),piH=ce(314160n*K,100000n);
function FF(t){if(t===null)return [z,z];let h=o+t,n=o-t,lo=ml(h,h),hi=mh(h,h);return n>=0n?[dl(n,hi),dh(n,lo)]:[dl(n,lo),dh(n,hi)]}
function U(p,q,j,x){return ml(ml(o-j,p),o-x)+ml(j,ml(o-q,o-ml(x,p))+ml(q,o-x))}
let L=z,H=z;
for(let i=0;i<N;i++){
 let t0=BigInt(i)*K/BigInt(N),t1=BigInt(i+1)*K/BigInt(N),p0=o-ml(t1,t1),p1=o-ml(t0,t0);
 let w0=dl(4n*sqlo(p0),piH)/BigInt(N),w1=ce(dh(4n*sqhi(p1),piL),BigInt(N));
 let a0=min(ml(p0,o-p0),ml(p1,o-p1)),a1=p0<=o/2n&&o/2n<=p1?o/4n:max(ml(p0,o-p0),ml(p1,o-p1));
 for(let qj=0;qj<N;qj++){
  let q0=BigInt(qj*qj)*K/BigInt(N*N),q1=BigInt((qj+1)**2)*K/BigInt(N*N);
  for(let jj=0;jj<N;jj++){
   let j0=BigInt(jj*jj)*K/BigInt(N*N),j1=BigInt((jj+1)**2)*K/BigInt(N*N);
   let W=BigInt((jj+1)**3-jj**3)*K/BigInt(N**4*NX);
   let A0=dl(4n*ml(ml(a0,o-q1),o-j1),q1);
   let A1=q0===0n?null:dh(4n*mh(mh(a1,o-q0),o-j0),q0);
   let E=[];
   for(let k=0;k<=NX;k++){
    let x=BigInt(k)*K/BigInt(NX),m=o,M=z;
    for(let p of [p0,p1])for(let j of [j0,j1]){m=min(m,U(p,q1,j,x));M=max(M,U(p,q0,j,x));}
    E.push([m,M]);
   }
   for(let k=0;k<NX;k++){
    let tl=dl(A0,4n*E[k][1]),tu=A1===null||E[k+1][0]===0n?null:dh(A1,4n*E[k+1][0]);
    let [fl0,fh0]=FF(tl),[fl1,fh1]=FF(tu),l=min(fl0,fl1),h=max(fh0,fh1);
    if(tl<=3n*o&&(tu===null||tu>=3n*o))l=min(l,fmin);
    L+=ml(W,ml(l,l>=0n?w0:w1));
    H+=mh(W,mh(h,h>=0n?w1:w0));
   }
  }
 }
}
let lo=fl(2n*L,5n),hi=ce(2n*H,5n);
if(1000n*lo<=135n*K||1000n*hi>=264n*K)throw Error("directed plus mass "+[String(lo),String(hi),String(K)]);
console.log("plus",String(lo),String(hi),String(K));}
{
const K=1n<<48n,o=K,z=0n,N=16,NX=8,NY=32;
const min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b;
function fl(a,b){return a>=0n?a/b:-((-a+b-1n)/b)}
function ce(a,b){return -fl(-a,b)}
const ml=(a,b)=>fl(a*b,K),mh=(a,b)=>ce(a*b,K),dl=(a,b)=>fl(a*K,b),dh=(a,b)=>ce(a*K,b);
function isq(n){if(!n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2)),y;while((y=(x+n/x)/2n)<x)x=y;return x}
const sqlo=x=>isq(x*K),sqhi=x=>isq(x*K)+1n;
const fmin=-K/8n,piL=fl(314159n*K,100000n),piH=ce(314160n*K,100000n);
function FF(t){if(t===null)return [z,z];let h=o+t,n=o-t,lo=ml(h,h),hi=mh(h,h);return n>=0n?[dl(n,hi),dh(n,lo)]:[dl(n,lo),dh(n,hi)]}
function U(p,q,j,x){return ml(ml(o-j,p),o-x)+ml(j,ml(o-q,o-ml(x,p))+ml(q,o-x))}
function gL(y,a,b){let U=fl(a+b,2n);return dl(U,o-ml(y,U))}
function gU(y,a,b){return ce(dh(a,o-mh(y,a))+dh(b,o-mh(y,b)),2n)}
let Yb=[];
for(let k=1;k<NY;k++){let a=BigInt(k)*K/BigInt(NY),b=BigInt(k+1)*K/BigInt(NY),Y0=o-ml(b,b),Y1=o-ml(a,a),pL=ml(ml(Y0,Y0),sqlo(Y0)),pH=mh(mh(Y1,Y1),sqhi(Y1));Yb.push([Y0,Y1,fl(dl(256n*ml(ml(a,a),pL),5n*piH),BigInt(NY)),ce(dh(256n*mh(mh(b,b),pH),5n*piL),BigInt(NY))]);}
let L=z,H=z;
for(let i=0;i<N;i++){
 let t0=BigInt(i)*K/BigInt(N),t1=BigInt(i+1)*K/BigInt(N),p0=o-ml(t1,t1),p1=o-ml(t0,t0);
 let w0=dl(4n*sqlo(p0),piH)/BigInt(N),w1=ce(dh(4n*sqhi(p1),piL),BigInt(N));
 let a0=min(ml(p0,o-p0),ml(p1,o-p1)),a1=p0<=o/2n&&o/2n<=p1?o/4n:max(ml(p0,o-p0),ml(p1,o-p1));
 for(let qj=0;qj<N;qj++){
  let q0=BigInt(qj*qj)*K/BigInt(N*N),q1=BigInt((qj+1)**2)*K/BigInt(N*N);
  for(let jj=0;jj<N;jj++){
   let j0=BigInt(jj*jj)*K/BigInt(N*N),j1=BigInt((jj+1)**2)*K/BigInt(N*N);
   let W=BigInt((jj+1)**3-jj**3)*K/BigInt(N**4*NX);
   let A0=dl(4n*ml(ml(a0,o-q1),o-j1),q1);
   let A1=q0===0n?null:dh(4n*mh(mh(a1,o-q0),o-j0),q0);
   let E=[];
   for(let k=0;k<=NX;k++){
    let x=BigInt(k)*K/BigInt(NX),m=o,M=z;
    for(let p of [p0,p1])for(let j of [j0,j1]){m=min(m,U(p,q1,j,x));M=max(M,U(p,q0,j,x));}
    E.push([m,M]);
   }
   for(let k=0;k<NX;k++)for(let [Y0,Y1,wy0,wy1] of Yb){
    let ll=E[k+1][0],lh=E[k][0],ul=E[k+1][1],uh=E[k][1];
    let tl=dl(ml(Y0,A0),4n*(o-ml(Y0,ll))),tu=A1===null?null:dh(mh(Y1,A1),4n*(o-mh(Y1,uh)));
    let [fl0,fh0]=FF(tl),[fl1,fh1]=FF(tu),l=min(fl0,fl1),h=max(fh0,fh1);
    if(tl<=3n*o&&(tu===null||tu>=3n*o))l=min(l,fmin);
    let G0=gL(Y0,ll,lh),G1=gU(Y1,ul,uh), wL=ml(w0,wy0),wH=mh(w1,wy1);
    L+=ml(W,ml(l,l>=0n?ml(wL,G0):mh(wH,G1)));
    H+=mh(W,mh(h,h>=0n?mh(wH,G1):ml(wL,G0)));
   }
  }
 }
}
const om=dh(128n*o,5n*BigInt(NY*NY)*piL),omL=ce(om,8n);
let lo=fl(L,4n)-omL,hi=ce(H,4n)+om;
if(1000n*lo<=74n*K||1000n*hi>=301n*K)throw Error("directed minus mass "+[String(lo),String(hi),String(K)]);
console.log("minus",String(lo),String(hi),String(K));}