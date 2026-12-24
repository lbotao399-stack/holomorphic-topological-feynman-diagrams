# Full two-sided directed enclosure of the balanced physical finite δ⁷ coefficient

The target is the actual finite local collision coefficient of the canonical geometric tube at the unique algebraic balance, normalized by removing \(128\sqrt\pi I_0\). Radius of the \(u\)-disk is one in the tangent scaling and radius of the \(y\)-disk is \(\rho_*\), where the verified cubic root lies in \((0.85506118535,0.85506118536)\). This is neither the full-period integral nor an estimate of the shape integral outside the local tube.

## Exact full reduced kernel

Use the two radial orderings. In each let \(t\in[0,1]\) be smaller/greater radius, \(c_\theta=\cos\theta\),
\[
 T=1+t,\qquad d=\sqrt{(1-t)^2+2t(1-c_\theta)},\qquad e=T+d,\qquad \lambda=2d/e .
\]
Use \((Y,U)=(1,t)\) if \(y\) has greater *point radius*, and \((t,1)\) otherwise. The greater radius endpoint in those sectors is \(R=\rho_*\) and \(R=\min(1,\rho_*/t)\), respectively. The common radial integral is performed exactly: its weight is \(R^7/7\) and its logarithmic average replaces \(\log(e\,r)\) by \(L_*=\log(eR)-1/7\).

The exact remaining integrand before \(2\pi t R^7\,dt\,d\theta/7\) is
\[
 G=e^3K(\lambda)-\frac{T(3d^2+2T^2)}{96}L_*
      +{\cal X}+W(eF(\lambda)-TL_*/2),
 \quad W=\frac{-835Y^2+29U^2+798t c_\theta}{2352},
\]
where \(K,F\) are the stable elementary functions of the previous proof, and
\[
 {\cal X}=-\frac{T-d}{12e}\,{\cal R}(\lambda)\,
                  \frac{t^2(1-c_\theta^2)}d,\qquad
 {\cal R}(\lambda)=\int_0^1
      \left(1+\frac{\lambda u}{1-u}\right)^{-1/2}\,du .
\]
This formula keeps the actual cross-distance curvature term, area contribution (inside \(W\)), both site Hessians and the mixed gradient term. No sign term is discarded. The denominator near \(d=0\) is handled by the exact bounds
\[
   0\le\frac{t^2(1-c_\theta^2)}d\le d ,
\]
with zero-continuation at \(d=0\): \(t^2(1-c_\theta^2)\le t(1+c_\theta)d^2/2\le d^2\). For \({\cal R}\) set \(q=1-\lambda\). Elementary integration, or expansion of \(\operatorname{atanh}\sqrt q/\sqrt q\), gives
\[
 {\cal R}(\lambda)=\sum_{k\ge0}\frac{2q^k}{(2k+1)(2k+3)}.
\]
After terms \(0,\ldots,N\), the tail lies in \([0,q^{N+1}/(2N+3)]\) by telescoping the denominators and bounding the remaining powers by \(q^{N+1}\). This includes all \(q\in[0,1]\) and both endpoints. The replay takes \(N=8\) within this one-dimensional series.

## Exact directed integration, no numerical quadrature hypothesis

The replay partitions \(t\in[0,1]\), \(\theta\in[0,\pi]\) into equal grids of the supplied size, using reflection for the other half of the angle. Each cell is enclosed pointwise by outward fixed-integer interval arithmetic at scale \(10^{12}\), then multiplied by its exact \(\int t\,dt\) and angle-width factors; no sample-based error estimate is used. For cell \((i,j)\) on an \(n\times n\) grid, normalized weight is \((2i+1)/(2n^3)\), and the shared prefactor is \(4\pi^2/7\). The calculation sums the two radial orderings separately before multiplying by that prefactor. Exact \(R\) is interval-enclosed over each \(t\)-cell and the complete rational balance bracket. An interval touching \(t=0\) uses the globally valid \(R\in[\rho_*,1]\) whenever required instead of dividing by zero.

All products, reciprocals and roots round out by integer floor/ceiling and integer square root. Cosine endpoint intervals are enclosed by the alternating Taylor series on \([0,\pi/2]\), with symmetry for the other half; cosine monotonicity gives the entire cell range. The logarithm is evaluated at directed interval endpoints by an exact power-of-two reduction into \([1,2]\), then using twelve positive atanh terms and their geometric tail. Rational Machin and positive atanh series independently verify the stored outward \(\pi,\log2\) endpoints. Near \(\lambda=0\), the endpoint product in \(F,K\) uses
\(0\le-(1-\sqrt{1-\lambda})^2\log\lambda
 \le x^2(1-x)/(1+x)\), \(x=\sqrt{1-\lambda}\), when a positive log lower endpoint is unavailable. No singular angular cell or zero-distance sector is omitted. Only exact geometric clamping is used: \(e\in[2,4]\), \(d\le T\), \(\lambda\in[0,1]\) and the quotient bound above.

Replay: ht_mixed_K5_balanced_finite_delta7_full_interval_replay_20261221.py
SHA-256: 393e993e8e75eecde51a2d951e83512f90ba5d8ebc260247d3bb716d964cdc76.


## Outputs and coefficient

The inexpensive N=48 run exited zero and returned directed interval
[-5.491927458850, -4.082930064628]. The independent N=192 execution exited zero
in 34.942 s and returned the integer-scaled endpoints
[-4942847075802, -4581622245294], which are the exact decimal interval

    -4.942847075802 <= C7_balanced <= -4.581622245294 .

These bounds are for the finite local coefficient after removing 128 sqrt(pi) I0.
They include all terms, and are strict enough to independently confirm the
physical sign at the unique zero of the local δ⁷ logarithm. No change to the
full undamped mixed K5 enclosure is asserted.

