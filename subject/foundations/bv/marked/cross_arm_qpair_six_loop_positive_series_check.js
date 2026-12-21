// Independent positive-series check of the q-arm six-loop master.
let h=0, S=0, N=2000;
for(let n=0;n<N;n++){
 if(n>0)h+=1/(2*n-1)-1/(2*n);
 const I=2*(Math.LN2-h)-1/(2*n+1);
 const x=2*n+1;
 const a=24/(7*(x+2)*(x+4));
 S+=a*I;
}
const exact=2/21;
// a_n<=6/(7n²), I_n<=1/(4n²) for n>=1.
const tail=1/(14*(N-1)**3);
if(S>exact+1e-13||S+tail+1e-13<exact)throw Error(JSON.stringify({S,exact,tail}));
console.log({partial:S,exact,Jq:4*Math.PI*exact,analyticTailBound:tail});