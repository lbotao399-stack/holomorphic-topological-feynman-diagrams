// Positive rational-master independent sum for one tip pair + h hub pairs.
const Nmax=2400;
for(let h of [0,1,2,5]){
 let H=0,S=0,N=2*h+7;
 const B=n=>8/((2*n+1)*(2*n+3)*(2*n+5));
 const C=n=>48/((2*n+1)*(2*n+3)*(2*n+5)*(2*n+7));
 for(let n=0;n<Nmax;n++){
    if(n>0)H+=1/(2*n-1)-1/(2*n);
    const I=2*(Math.LN2-H)-1/(2*n+1);
    const coeff=3*(n+2)*(n+1)/2*B(n+1)-3*(n+1)*n/2*B(n)+(9*n/N)*B(n)
      +(18*h/N)*(n+1)*n/2*C(n)+(15*(2*h+3)/(N*(N+2)))*n*(n-1)/2*C(n);
    S+=I*coeff;
 }
 const closed=((30-19*h-16*h*h)/5+3/8*h*(h+2)*Math.PI**2)/((2*h+7)*(2*h+9));
 if(Math.abs(S-closed)>2e-9)throw Error(JSON.stringify({h,S,closed}));
 text({h,S,closed,loops:6+2*h});
}
