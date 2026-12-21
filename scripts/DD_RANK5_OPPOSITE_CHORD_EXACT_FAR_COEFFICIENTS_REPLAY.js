const Q=(a,b=1n)=>[a,b],M=(a,b)=>[a[0]*b[0],a[1]*b[1]],A=(a,b)=>[a[0]*b[1]+b[0]*a[1],a[1]*b[1]],S=(a,b)=>A(a,[-b[0],b[1]]),E=(a,b)=>a[0]*b[1]===b[0]*a[1];
const phiM=Q(1n,8n),phi1=Q(3n,32n),phi2=M(Q(4n),phiM);
const T0=S(M(Q(2n),phi2),M(Q(4n,3n),phiM)),Tc=M(Q(16n,15n),phi1);
if(!E(T0,Q(5n,6n))||!E(Tc,Q(1n,10n)))throw Error("coarea moments");
const Ic=M(Q(5n,512n),Tc),K=M(M(Q(16n),Q(128n,231n)),Ic);
if(!E(Ic,Q(3n,3072n))||!E(K,Q(2n,231n)))throw Error("mixed coefficient");
if(!E(A(Q(-40n,693n),M(Q(2n),K)),Q(-4n,99n))||!E(S(Q(-40n,693n),M(Q(2n),K)),Q(-52n,693n)))throw Error("far coefficient split");
console.log("opposite DD exact far coefficients -4/99 and -52/693");
