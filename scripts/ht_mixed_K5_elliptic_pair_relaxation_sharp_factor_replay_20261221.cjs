"use strict";
const eps=2**-49,tiny=2**-1022;
const D=x=>x-Math.abs(x)*eps-tiny,U=x=>x+Math.abs(x)*eps+tiny;
const pl=3.141592653589793,ph=3.141592653589794,al=D(pl/4),ah=U(ph/4);
const N=4096,last=Math.ceil(.9*N);let minSlack=1,imin=0;
for(let i=0;i<last;i++){
 const l=D(i/N),h=U((i+1)/N),u=Math.max(0,l);
 const rh=D(Math.sqrt(D(1-h))),rl=U(Math.sqrt(U(1-u)));
 const S=U(U(2*ah)/D(1+rh)), L1=D(al/U(U(1+rl)*U(1+rl)));
 const u2=D(u*u),u4=D(u2*u2);
 const J=Math.min(1,U(U(S-D(D(u2*L1)/2))-D(D(u4*al)/64)));
 const lo=D(D(2/3)+D(2*u/15)),s=D(lo-U(ah*J));
 if(s<minSlack){minSlack=s;imin=i;}
 if(s<0)throw Error("counter-certificate "+i+"/"+N+" "+s);
}
console.log(JSON.stringify({N,last,minSlack,imin,analyticTail:".9–1 covered by J<=1 and 2/3+2*.9/15>pi/4"}));
