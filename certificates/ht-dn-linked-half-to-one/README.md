# Adjacent fixed-source corridor λ=[1/2,1]: frozen and not run

This is a separate trial, not a retroactive enlargement of the
verified λ=[1,2] theorem. One 20+1s/512MiB process after Go only:
  (ulimit -v 524288; TIMEFORMAT='elapsed=%R'; time timeout -k 1s 20s python3 -I check.py)
Verify SHA256SUMS and use a fresh log. The p=1 DG and radial V
stage comes first; the 16x16 adaptive moderate stage (cap 12
subdivision levels and 16,384 visited cells) runs only if that
stage passes. First failure ends both. There is no broader source
trial or claim about signed carrier observables.

Initial interval: prior small-p scalar inequalities and linked
moment bounds a>12/25, a<6/5, d<12/5 are unchanged because
λ≤1<2. Here the exact native δ1=13/100 gives
Delta>=δ1 λ²/2>=13/800. For h<=1/60:
 a/2-dh > 12/50-(12/5)/60 =1/5
 and (5/2)ad h² < (5/2)*(6/5)*(12/5)/3600 = 1/500.
Hence cancellation yields
 J/h >= Delta(a/2-dh) -(5/2)ad h² + d² h³
     > 13/4000-1/500 = 1/800 >0.
The lower factors used in forming the product are positive. This
gives strict J>0 for 0<p<=1/3600.

Moderate cover: λ=[1/2,1], h=[1/60,1], same degree 40 erfc
moment coefficients and exact tails, evaluated on directed whole
cells. Each accepted cell needs H>0 and J>0, J<0, or DJ<0.
If the bounded cover passes, every critical point there is simple
downward. Endpoints of opposite sign then imply exactly one.

Late propagation: exact DG(1)<0, not merely J(1)<0, and exact
single downward zero of radial V suffice by the unchanged TP2
proof. Scalar h=1 uses the existing conservative degree-120 h≤3
tail, while the V/V′ modal factorial remainder uses λ≤2,
both bounds remain valid on this separate smaller interval.
If both stages pass, every λ in this closed strip has exactly one
global simple maximum, with no p>1 sweep.
