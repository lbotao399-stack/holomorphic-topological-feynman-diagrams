const assert=require('node:assert/strict');
const D=1n<<92n,n=14871437192588744451273588n,span=56n;
assert.equal(18647n*n-span*D,9120530277136205494769260n);
assert(18647n*n>span*D&&18646n*n<span*D);
for(const [a,b] of [[4169n,4500n],[7991n,18000n],[4661n,18000n],[1157n,9000n],[43n,1800n],[97n,60000n],[1n,1000n]])assert(18647n*a>b);
console.log(JSON.stringify({finiteNumeratorMagnitude:String(n),denominator:String(D),uSpan:'1/56',strictUniversal:'1/18647'}));
