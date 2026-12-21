'use strict';
function gt([a,b],[c,d]){return a*d>c*b;}
const C=(a,b=1)=>[BigInt(a),BigInt(b)];
if(!gt(C(3,100),C(21,1000)))throw Error('outer shape strip');
if(!(40n*100n*30n*243n*3n**5n<10n**10n))throw Error('positive box lower');
if(!(2n*10n**17n*2n**45n<5n**45n))throw Error('negative tail upper');
if(!(1000n*64n*80n<10n**7n))throw Error('tail integral coarse constant');
if(!(4n*900n<100n*900n*900n))throw Error('tail scale sanity');
console.log('Exact positive box >1e-10 and entire adverse tail <1e-10 at w>=900.');
