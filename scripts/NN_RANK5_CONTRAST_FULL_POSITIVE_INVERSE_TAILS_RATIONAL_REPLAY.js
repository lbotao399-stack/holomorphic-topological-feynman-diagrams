
const g=(a,b)=>{while(b){let r=a%b;a=b;b=r;}return a<0n?-a:a;};
const Q=(a,b=1n)=>{let z=g(a,b);return[a/z,b/z];};
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
const sub=(a,b)=>add(a,[-b[0],b[1]]);
const mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]);
const div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]);
const lt=(a,b)=>a[0]*b[1]<b[0]*a[1];
const P=(a,k)=>Q(a[0]**k,a[1]**k);

const K=[[52067n,38449n,1n,13922n],[52057n,38358n,1n,14992n],[52044n,38206n,1n,16042n],[52030n,37996n,1n,16634n],[52013n,37729n,1n,16778n],[51995n,37406n,1n,16623n],[51974n,37031n,28757n,16285n],[51951n,36605n,27874n,15742n],[51925n,36133n,27028n,15233n],[51896n,35617n,26215n,14801n],[51865n,35061n,25427n,14420n],[51829n,34468n,24670n,14104n],[51790n,33843n,23936n,13825n],[51747n,33188n,23229n,13584n],[51700n,32508n,22545n,13364n],[51648n,31806n,21884n,13169n],[51590n,31087n,21244n,12972n],[51527n,30353n,20617n,12779n],[51457n,29608n,20014n,12588n],[51381n,28855n,19415n,12405n],[51298n,34291n,18836n,12237n],[51207n,34420n,18267n,12069n],[51108n,34532n,17710n,11905n],[51001n,34630n,17165n,11744n],[50884n,34710n,16627n,11587n],[50757n,34773n,16100n,11431n],[50620n,34816n,15581n,11275n],[50472n,34835n,15071n,11121n],[50313n,34826n,14565n,10967n],[50141n,34782n,14070n,10811n],[49957n,34691n,13581n,10654n],[49761n,34524n,13096n,10496n],[49550n,34279n,12618n,10338n],[49326n,34001n,12143n,10174n],[49087n,33692n,11667n,10004n],[48833n,33349n,11194n,9829n],[48565n,33024n,10717n,9645n],[48280n,32702n,10235n,9449n],[47980n,32355n,9746n,9243n],[47663n,32002n,29253n,8964n]];
const d=(j,i)=>Q(K[j][i],1000000n),T0=Q(5n,2048n),T1=Q(5n,4096n), L=[],R=[];
for(let j=0;j<40;j++){
 L.push(sub(d(j,0),mul(Q(2n),add(d(j,2),T0))));
 R.push(sub(d(j,1),mul(Q(2n),add(d(j,3),T1))));
}
let v=Q(0n);
for(let j=0;j<40;j++){
 if(!lt(Q(1n,1000n),R[j]))throw Error("reciprocal density gap");
 v=add(v,mul(R[j],Q(BigInt((j+1)**3-j**3),3n*40n**3n)));
}
const namedRec=v;let worst=v;
for(let j=39;j>=6;j--){
 let m=L[j];
 v=add(v,mul(m,lt(m,Q(0n))?Q(1n,BigInt(j)):Q(2n,BigInt(2*j+1))));
 if(lt(v,worst))worst=v;
}
const at15=v, atZero=sub(v,Q(13n,3360n));
if(!lt(Q(28n,10000n),worst)||!lt(Q(99n,10000n),at15)||!lt(Q(6n,1000n),atZero))throw Error("tail gaps");
console.log([namedRec,worst,at15,atZero].map(q=>Number(q[0])/Number(q[1])));
