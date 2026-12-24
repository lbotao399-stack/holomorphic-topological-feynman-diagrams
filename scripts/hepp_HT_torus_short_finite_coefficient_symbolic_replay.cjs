"use strict";
const cases=[[1,0,1],[40,3,40],[9,30,400],[80,-9,7],[3,2,2],[17,-8,5]];
const x=[1,0],y=[0,1],d=[1,-1],a=[1,1],b=y,c=[1,2];
const mv=([u,v,w],[s,t])=>[u*s+v*t,v*s+w*t], dot=(u,v)=>u[0]*v[0]+u[1]*v[1];
for(const Q of cases){
 const [u,v,w]=Q, det=u*w-v*v;if(det<=0)throw Error("non SPD");
 const qi=[w,-v,u], cv=(l,r)=>dot(l,mv(qi,r)); // det times dual covariance
 const ga=mv(Q,a),gb=mv(Q,b),gc=mv(Q,c),qa=dot(a,ga),qb=dot(b,gb),ab=dot(a,gb);
 const wick=(j,k,l,r)=>cv(j,k)*cv(l,r)+cv(j,l)*cv(k,r)+cv(j,r)*cv(k,l);
 if(cv(d,ga)!==0||cv(d,gb)!==-det||cv(d,gc)!==-det)throw Error("second moments");
 if(wick(d,gc,ga,ga)+wick(d,gc,gb,gb)!==-(qa+3*qb+2*ab)*det*det)throw Error("fourth moments");
 const C=qa+2*qb,E=qa+3*qb+2*ab,F=qa+qb-2*ab;
 if(E!==2*C-F)throw Error("color identity");
 // Direct quotient differentiation after clearing universal denominators, at exact integer test values.
 for(let m=1n;m<=12n;m++)for(let s=1n;s<=31n;s++){
  const j=s+m*m,jm=s+(m-1n)**2n,jp=s+(m+1n)**2n,h=j*jm*jp;
  const AA=BigInt(C),BB=BigInt(E),FF=BigInt(F);
  const numerator=(-AA*s*j+BB*s*s)*jm*jp;
  const minusHalfA_Rprime=-AA*(2n*s*h-s*s*(4n*jm*jp+j*jp+j*jm));
  const twiceMinusPositive=-s*s*(2n*FF*jm*jp+AA*j*(jp+jm));
  if(2n*numerator!==minusHalfA_Rprime+twiceMinusPositive)throw Error("IBP");
 }
}
console.log(JSON.stringify({gram_fixtures:cases.length,exact_quotient_checks:cases.length*12*31}));
