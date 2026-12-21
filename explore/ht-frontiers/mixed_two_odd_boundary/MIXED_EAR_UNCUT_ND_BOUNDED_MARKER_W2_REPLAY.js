// Exact arithmetic checks for the W^2-stable actual marker extension.
function gt(a,b,c,d){return a*d>c*b}
const kapN=1003n,kapD=1000n;
if(!gt(kapN,kapD,2048n**3n,2047n**3n))throw Error("kappa");
const N=999n*125n*157n-1003n*384n*50n,D=1000n*125n*157n;
const margin=32n*N*16384n-9009n*D;
if(margin<=0n)throw Error("linear strict gap");
if(!gt(7n,50n,kapN*(160n*693n+80n*9009n),kapD*9009n*693n))throw Error("active perturbation");
if(!gt(3n,20n,kapN*50n*512n*(144n*693n+48n*9009n),kapD*157n*100n*9009n*693n))throw Error("mixed perturbation");
if(!(7/50+2*3/20<1/2)||2n*96n**2n<=16384n)throw Error("finite marker");
console.log(JSON.stringify({margin:String(margin),BoverM:96,BoverAAtMoneThird:32,finiteErrorDen:"18432",linearGapDen:"16384"}));