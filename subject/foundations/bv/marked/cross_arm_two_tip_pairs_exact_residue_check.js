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
const R=residues(2,[[F(25,21),F(30,7),F(5)],[F(25,33),F(50,21),F(15,7)]]);
console.log(R.map(e=>e.join("/")));

const es=["-10/231","40/33","-90/77","0/1","0/1"];
if(R.map(e=>e.join("/")).join(",")!==es.join(","))throw Error("wrong residues");
let h=0,S=0;
for(let n=0;n<1600;n++){if(n)h+=1/(2*n-1)-1/(2*n);let w=2*(Math.LN2-h)-1/(2*n+1);S+=w*R.reduce((v,[a,b],k)=>v+Number(a)/Number(b)/(2*n+1+2*k),0);}
const exact=5*Math.PI**2/924;
if(Math.abs(S-exact)>1e-9)throw Error(JSON.stringify({S,exact}));
text({S,exact});
