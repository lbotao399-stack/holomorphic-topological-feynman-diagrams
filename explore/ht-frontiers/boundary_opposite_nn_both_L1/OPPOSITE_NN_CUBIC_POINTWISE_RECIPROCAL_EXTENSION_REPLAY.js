
const S=10000000000n;
const ceil=(a,b)=>(a+b-1n)/b;
function isqrt(n){if(n<2n)return n;let l=1n,h=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(l+1n<h){let m=(l+h)>>1n;if(m*m<=n)l=m;else h=m;}return l;}

const upRoot=(a,b)=>{let q=ceil(a*S*S,b), z=isqrt(q);return z*z===q?z:z+1n};
const downRoot=(a,b)=>isqrt((a*S*S)/b);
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


function run(m,ll,hh,vd){
 const n=2n**42n, C=BigInt(m), V=BigInt(vd),L=BigInt(ll),H=BigInt(hh);
 let zb=[];for(let j=0n;j<C;j++)zb.push(j*n/C);
 for(let k=0;;k++){let z=n-(n/C)/(2n**BigInt(k)); if(z>=n)break; if(zb.at(-1)!==z)zb.push(z);}
 let p=0n,mn=0n, bb=0n, ww=0n;
 function D(j,y){return (n*n-j*j)*(2n*n-y)+j*j*y;}
 for(let iz=0;iz<zb.length-1;iz++)for(let iy=0n;iy<2n*C;iy++){
  const z=zb[iz],Z=zb[iz+1],y=iy*n/C,Y=(iy+1n)*n/C;
  let cand=[D(z,y), D(Z,y), D(z,Y), D(Z,Y)], Dlo=cand.reduce((a,b)=>a<b?a:b);
  let h=ceil((2n*n-y)*S,2n*n);
  if(Dlo>0n){
   let Rn=(2n*n-y)*n*n,Rd=Rn+z*z*y,slo=downRoot(z*z*y,D(z,y));
   let RR=upRoot(Rn,Rd),ph=phase([n,y,z,Y,Z].join(","),n,y,z,Y,Z);
   let a=ceil(Y*(2n*n-y)**2n*RR*ph,4n*Dlo*(S+slo));if(a<h)h=a;
  }
  const cA=y>n?y-n:n-y,cB=Y>n?Y-n:n-Y,c=cA>cB?cA:cB, cl=y>=n?y-n:Y<=n?n-Y:0n;
  const T=n*n-Z*Z,J=Z*Z, TL=n*n-z*z;
  let y0=y*(2n*n-y),y1=Y*(2n*n-Y),yy=y<=n&&Y>=n?n*n:y0>y1?y0:y1;
  const fn=2n*J*Y*n+yy*T,fd=T*n*n;
  let g=upRoot(fn,fd), BU=ceil(2n*S*J*Y,n*T), BL=(2n*S*z*z*y)/(n*TL);
  let global=ceil(S*V*V,3n*(V-H)*(V-H));
  let sum=0n;
  for(let sig=0;sig<2;sig++){
    let base=S+(S+BL)*L*L/(V*V),min=sig?base+2n*S*cl*L/(n*V):base-ceil(2n*S*c*H,n*V);
    let bd=global;
    if(min>0n){let v=ceil(3n*BU*H*H*S,V*V*min)-S;if(v<0n)v=0n;let ub=ceil(v*S,min);if(ub<bd)bd=ub;}
    sum+=bd;
  }
  let cap=ceil(8n*g*sum,25n*S);
  p+=ceil(h*cap,S)*(Z-z)*(Y-y);
 }
 let den=12n*n*n*S;
 return [5n*p,den];
}



if(25n*500000n**2n>=4n*2n**41n||2n*10000n*50n>=6n*3n*157n*19n**2n)throw Error("native omitted strip");
for(let i=50;i<81;i++){let h=BigInt(i+1),P=13n*10000n+11n*h*h,Q=13n*10000n,root=upRoot(P,Q);
 const [a,d]=run(64,i,i+1,100), el=80n*Q*S*S/(2079n*P*root);
 if((el*d-2n*a*S)*1000000n<=10024n*d*S)throw Error("cubic pointwise margin at "+i);
 console.log([i,i+1,a,d,el].map(String));
}
console.log("Cubic signed ratio quotient < -.01 on [.5,.81].");
