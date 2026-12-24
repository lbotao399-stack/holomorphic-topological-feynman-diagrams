// Independent positive-series sanity check for generalized cross-arm masters.
const N=1200;
for(let m of [0,1,2,5]){
 let h=0,S=0,d=(2*m+10)/(2*m+7);
 for(let n=0;n<N;n++){
   if(n>0)h+=1/(2*n-1)-1/(2*n);
   const I=2*(Math.LN2-h)-1/(2*n+1);
   S+=(1+d*n)*8/((2*n+1)*(2*n+3)*(2*n+5))*I;
 }
 let exact=((5*m+12)/3-(m+2)*Math.PI**2/8)/(2*m+7);
 let tail=(17/28)/(3*(N-1)**3);
 if(S>exact+1e-13||S+tail+1e-13<exact)throw Error(JSON.stringify({m,S,exact}));
 text({m,loops:4+2*m,phase:m%2?"+i":"-i",master:4*Math.PI*exact,tail});
}
