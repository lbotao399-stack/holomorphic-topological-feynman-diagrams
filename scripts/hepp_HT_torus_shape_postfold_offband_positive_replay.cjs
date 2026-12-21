// Compact shape/radius positivity via integer corners + rigorously inflated IEEE envelopes.
// All denominator endpoints before products are exact integers; see proof note for error budget.
const pieces=[[16,9,0,3],[16,9,1,3],[17,9,0,3],[17,9,1,3],[16,9,2,3],[16,9,3,3],[17,9,2,3],[17,9,3,3],[18,9,0,3],[18,9,1,3],[19,9,0,3],[19,9,1,3],[18,9,2,3],[18,9,3,3],[19,9,2,3],[19,9,3,3],[16,9,4,3],[16,9,5,3],[17,9,4,3],[17,9,5,3],[16,9,6,3],[16,9,7,3],[17,9,6,3],[17,9,7,3],[18,9,4,3],[18,9,5,3],[19,9,4,3],[19,9,5,3],[18,9,6,3],[18,9,7,3],[19,9,3,2],[20,9,0,2],[21,9,0,2],[20,9,1,2],[21,9,1,2],[22,9,0,2],[23,9,0,2],[22,9,1,2],[23,9,1,2],[20,9,2,2],[21,9,2,2],[20,9,3,2],[21,9,3,2],[22,9,2,2],[23,9,2,2],[22,9,3,2],[23,9,3,2],[12,8,0,2],[12,8,1,2],[13,8,0,2],[13,8,1,2],[12,8,2,2],[12,8,3,2],[13,8,2,2],[13,8,3,2],[14,8,0,2],[14,8,1,2],[15,8,0,2],[15,8,1,2],[14,8,2,2],[14,8,3,2],[15,8,2,2],[15,8,3,2],[16,8,0,2],[16,8,1,2],[17,8,0,2],[17,8,1,2],[16,8,2,2],[16,8,3,2],[17,8,2,2],[17,8,3,2],[18,8,0,2],[18,8,1,2],[19,8,0,2],[19,8,1,2],[18,8,2,2],[18,8,3,2],[19,8,2,2],[19,8,3,2],[10,7,0,2],[10,7,1,2],[11,7,0,2],[11,7,1,2],[20,8,2,2],[20,8,3,2],[21,8,2,2],[21,8,3,2],[22,8,2,2],[22,8,3,2],[23,8,2,2],[23,8,3,2],[12,7,0,2],[12,7,1,2],[13,7,0,2],[13,7,1,2],[12,7,2,2],[12,7,3,2],[13,7,2,2],[13,7,3,2],[14,7,0,2],[14,7,1,2],[15,7,0,1],[14,7,1,1],[15,7,1,1],[16,7,0,1],[17,7,0,1],[16,7,1,1],[17,7,1,1],[9,6,0,1],[9,6,1,1],[10,6,0,1],[10,6,1,1],[11,6,0,1],[11,6,1,1],[12,6,0,1],[12,6,1,1],[13,6,0,1],[13,6,1,1],[7,5,0,1],[7,5,1,1],[8,5,0,1],[8,5,1,1],[9,5,0,1],[9,5,1,1],[10,5,0,1],[10,5,1,1],[11,5,0,1],[11,5,1,1],[12,5,0,0],[13,5,0,0],[7,4,0,0],[8,4,0,0],[9,4,0,0],[5,3,0,0],[6,3,0,0],[7,3,0,0]];
const M=24,R0=40,R=39,E=[];
const q=(u,v)=>9*u*u+60*u*v+400*v*v,s=u=>391*u*u;
for(let u=0;u<=8*R0;u++)for(let v=-2*R0;v<=2*R0;v++)if(u!==v&&(u>0||v>0)&&100*q(u,v)+3*s(u)<=40000*R0*R0)
 E.push([q(u+1,v+1),q(u,v+1),q(u-1,v-1),q(u,v-1),q(u,v),s(u+1),s(u),s(u-1),u-v]);
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
function validate(list){
 const D=Math.max(...list.map(c=>c[1])),F=Math.max(...list.map(c=>c[3])),X=2**D,Y=2**F;
 const r=list.map(([i,d,j,e])=>[i*2**(D-d),(i+1)*2**(D-d),j*2**(F-e),(j+1)*2**(F-e)]);
 let area=0;for(let k=0;k<r.length;k++){const a=r[k];if(a[0]<X/32||a[1]>X||a[2]<0||a[3]>Y)throw Error("range");area+=(a[1]-a[0])*(a[3]-a[2]);for(let j=0;j<k;j++){const b=r[j];if(Math.max(a[0],b[0])<Math.min(a[1],b[1])&&Math.max(a[2],b[2])<Math.min(a[3],b[3]))throw Error("overlap");}}
 if(area!==X*Y*31/32)throw Error("coverage");
}
validate(pieces);
function cell(i,d,j,e){
 const pd=2**d,pe=2**e,T=100*pd,X=81*pe,L=2*lcm(T,X),tl=(3*pd+97*i)*(L/T),tr=tl+97*(L/T),tm=(tl+tr)/2;
 const xl=(81*pe+19*j)*(L/X),xr=xl+19*(L/X),K=400*L,fac=K*K*K*K;
 let sum=0,abs=0,imax=0;
 for(let m=1;m<=M;m++){
  const k=m*m,n=(m-1)**2,p=(m+1)**2,lm=400*k*xl,hm=400*k*xr,lp=400*n*xl,lq=400*p*xl,hp=400*n*xr,hq=400*p*xr;
  for(const [a,b,c,d,z,s1,s0,sm,w] of E){
   const a0=a*L+s1*tl,b0=b*L+s0*tl,c0=c*L+sm*tl,d0=d*L+s0*tl,
         a1=a*L+s1*tr,b1=b*L+s0*tr,c1=c*L+sm*tr,d1=d*L+s0*tr,
         am=a*L+s1*tm,bm=b*L+s0*tm,cm=c*L+sm*tm,dm=d*L+s0*tm, W=w*k;
   const A=(a0+lm)*(b0+lm),B=(c0+lm)*(d0+lm),C=(a1+lm)*(b1+lm),D=(c1+lm)*(d1+lm),E0=(am+lm)*(bm+lm),F=(cm+lm)*(dm+lm);
   const G=(a0+hm)*(b0+hm),H=(c0+hm)*(d0+hm),I=(a1+hm)*(b1+hm),J=(c1+hm)*(d1+hm),K0=(am+hm)*(bm+hm),P=(cm+hm)*(dm+hm);
   const N0=W*(B-A),N1=W*(D-C),N2=W*(H-G),N3=W*(J-I),Nm0=W*(F-E0),Nm1=W*(P-K0);
   const magnitude=Math.abs(W)*Math.max(A+B,C+D,E0+F,G+H,I+J,K0+P);
   const lower=Math.min(2*N0,2*N1,4*Nm0-N0-N1,2*N2,2*N3,4*Nm1-N2-N3)-1e-12*magnitude;
   const cl=z*L+s0*tl+lp,dl=z*L+s0*tl+lq,ch=z*L+s0*tr+hp,dh=z*L+s0*tr+hq;
   imax=Math.max(imax,a1+hm,b1+hm,c1+hm,d1+hm,ch,dh,fac>0?L:0);
   const den=lower>=0?2*I*J*ch*dh*(1+1e-12):2*A*B*cl*dl*(1-1e-12);
   const g=lower*fac/den;
   sum+=g;abs+=Math.abs(g);
  }
 }
 if(imax>=2**51)throw Error("integer endpoint range");
 const inv=L/xl,tail=200*inv*inv*inv/(3*(M-1)**3)+400*(M*(M+1)*(2*M+1)/6)/R**6;
 return sum-1e-8*abs-tail*(1+1e-8)-1e-10;
}
const result=[];
function run(i,d,j,e){const z=cell(i,d,j,e);if(z>0){result.push({cell:[i,d,j,e],lower:z});return}
if(d+e>=26)throw Error("too fine "+[i,d,j,e,z]);
if(d<=e+7){run(2*i,d+1,j,e);run(2*i+1,d+1,j,e)}else{run(i,d,2*j,e+1);run(i,d,2*j+1,e+1)}}
for(const p of pieces)run(...p);
validate(result.map(r=>r.cell));
const report={reps:E.length,cells:result,worst:result.reduce((a,b)=>a.lower<b.lower?a:b),M,R0};
if(typeof console!=="undefined")console.log(JSON.stringify(report));