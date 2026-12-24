'use strict';
const assert=require('node:assert/strict');
function gaussLegendre(n){
 const nodes=[];
 for(let i=0;i<Math.ceil(n/2);i++){
  let x=Math.cos(Math.PI*(i+0.75)/(n+0.5)),dx=1,L=0;
  for(let step=0;Math.abs(dx)>2e-16&&step<35;step++){
   let p=1,q=x;for(let j=2;j<=n;j++)[p,q]=[q,((2*j-1)*x*q-(j-1)*p)/j];
   L=n*(x*q-p)/(x*x-1);dx=q/L;x-=dx;
  }
  const w=1/((1-x*x)*L*L);
  nodes.push([(1-x)/2,w]);if(i<n-1-i)nodes.push([(1+x)/2,w]);
 }
 return nodes;
}

function ap(p){
 if(p===0)return .5;
 const d=1-p;
 if(d<.25){let v=1,z=0;for(let k=0;k<35;k++){z+=v/((k+2)*(k+3));v*=d;}return z;}
 return (1-p*p+2*p*Math.log(p))/(2*d**3);
}
function IL(x){
 if(x<.5){let a=1,v=0;for(let j=0;j<70;j++){v+=(j+1)*a/(j+4);a*=x;}return v;}
 const d=1-x;
 return (1.5+1/d+3*Math.log(d)-3*d+d*d/2)/(x**4);
}
const Gp=gaussLegendre(120);let u2=0;
for(const [s,ws] of Gp)for(const [t,wt] of Gp)
 u2+=4*ws*wt*(1-s)**2*(1-s*t)**2*ap(t)*IL(s*s*t);
let zeta3=0;for(let m=1;m<=200000;m++)zeta3+=1/(m*m*m);
const target=-1723/1260+Math.PI**2/6-6*zeta3/35;
assert(Math.abs(u2-target)<1e-9,"pure holomorphic zeta coefficient double integral");
const val=1-3*(65/36-Math.PI**2/6+u2),closed=(18*zeta3-11)/35;
console.log("Pure holo coupled U2 check:",u2,target,Math.abs(u2-target));
console.log("Pure holo exact ζ3 coefficient:",val,closed,Math.abs(val-closed));
