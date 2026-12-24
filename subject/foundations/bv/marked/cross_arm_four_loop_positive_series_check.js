// Independent converging positive series check for the cross-arm master.
const N=1000;let h=0,S=0;
for(let n=0;n<N;n++){
  if(n>0)h+=1/(2*n-1)-1/(2*n);
  const i=2*(Math.LN2-h)-1/(2*n+1);
  if(i<=0)throw Error("positivity lost");
  S+=(1+10*n/7)*8/((2*n+1)*(2*n+3)*(2*n+5))*i;
}
const exact=(16-Math.PI**2)/28;
const tail=(17/28)/(3*(N-1)**3);
if(!(S<=exact+1e-13&&exact<=S+tail+1e-13))throw Error(JSON.stringify({S,exact,tail}));
console.log({partial:S,closed:exact,analyticTailBound:tail,master:4*Math.PI*exact});