const gd=(a,b)=>b?gd(b,a%b):a<0n?-a:a;
const F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b;}let g=gd(a,b);return[a/g,b/g];};
const A=(a,b)=>F(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),M=(a,b)=>F(a[0]*b[0],a[1]*b[1]);
const fact=n=>{let r=1n;for(let k=2;k<=n;k++)r*=BigInt(k);return r;};
const choose=(n,k)=>{let r=1n;for(let j=0;j<k;j++)r*=BigInt(n-j);return r/fact(k);};
function residues(p, coeff){
let R=[];
for(let k=0;k<=p+2;k++){let tot=F(0);for(let e=0;e<2;e++)for(let j=0;j<=p;j++)for(let l=0;l<=j;l++){
 let lo=j-l, hi=p+2-l;if(k<lo||k>hi)continue;
 // binom(seed+p+1,p+1) at N=−k−1/2; use doubled factors
 let nn=-2*k-1-2*(p-j+e+l)+2*(p+1);
 let b=1n;for(let t=0;t<p+1;t++)b*=BigInt(nn-2*t);
 let den=2n**BigInt(p+1)*fact(p+1);
 for(let z=lo;z<=hi;z++)if(z!==k)den*=BigInt(2*(z-k));
 let a=p-j+2;
 let num=b*choose(j,l)*((-1n)**BigInt(l))*2n**BigInt(a)*fact(a);
 tot=A(tot,M(coeff[e][j],F(num,den)));
 }R.push(tot);}
return R;}

const P=(...a)=>a.reduce((x,y)=>M(x,y),F(1));
for(let h=0;h<=4;h++)for(let p=0;p<=5;p++){
 let c=[],d=[];
 for(let j=0;j<=p;j++){let r=p-j,b=choose(p,j),k=BigInt((2*h+3)*(2*h+5)*(2*p+1))*b;
  c.push(F(k*BigInt((2*h+1)*(2*r+1)),BigInt((2*h+2*r+1)*(2*h+2*r+3)*(2*h+2*r+5))));
  d.push(F(k*BigInt(2*r+3),BigInt((2*h+2*r+3)*(2*h+2*r+5)*(2*h+2*r+7))));
 }
 const R=residues(p,[c,d])[0];
 let Bb=F(fact(p+1)); for(let j=0;j<p+2;j++)Bb=M(Bb,F(2,2*h+1+2*j));
 let C=F(1);for(let j=0;j<p+1;j++)C=M(C,F(Math.abs(1-2*j),2*(j+1)));
 const exact=P(C,Bb,F((2*h+3)*(2*h+5)*(2*p+1)),F(2*h+1,2),F(h-2*p+2-h*p*(h+3),(2*h+2*p+5)*(2*h+2*p+7)));
 if(String(R)!==String(exact))throw Error([h,p,R,exact].join(";"));
}
console.log("30 parameter pairs: beta formula equals independent finite denominator residue");
