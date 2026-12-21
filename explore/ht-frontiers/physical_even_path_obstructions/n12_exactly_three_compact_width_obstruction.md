# Exactly three added width integrations at fixed fourth width: a normalized third-kind obstruction

This is a finite compact domain for three *original* independent Schwinger widths in the strict physical 12-loop single-return graph. The fourth internal path width and all crossing widths are held. Ordinary algebraic-dlog exclusion persists for the resulting moving-w-cutoff function. It does not assert full independent (0,∞)^3 integration with the fourth frozen, crossing-width integration, or a fixed numerical arithmetic result.

## Actual fixed compact width domain and signed physical density

Use the four-path graph and oriented incidence list of [the four complete internal width integrations](n12_complete_four_internal_width_obstruction.md). Old crossing (0,4) is c0=1/1000, original distinguished edge (3,4) has width 1000, other old crossing and all four new crossing leaf widths equal 1, and all old internal held widths are 1000 except the prescribed active scales 1000x,1000y,1000z,1000w. Fix the fourth added internal width t4 on (4,13) equal to 1, hence a4=κ=1/2. The source remains the fixed two-side cut-tree potential source and is independent of all three free internal times.

For the other three added internal widths t_i on (4,10),(4,11),(4,12), put a_i=1/(1+t_i), σ=Σ_{i=1}^3 a_i and u_i=a_i/σ. Take the named domain
```
1/10 ≤ σ ≤ 9/10,
u1=v, u2=(1−v)t, u3=(1−v)(1−t),  1/4 ≤ v,t ≤ 3/4.
```
The map is a nonsingular positive Schwinger coordinate change on a set of nonzero volume. Each original t_i is in [13/27,159] because 1/160≤a_i≤27/40; thus this is an actual compact finite three-width domain, not formal half-axis limits. Its relative split integral is the strictly positive exact constant
```
[ (2/3)v^(3/2)−(4/5)v^(5/2)+(2/7)v^(7/2) ]_(1/4)^(3/4)
  * (sqrt(3)/16 + pi/24),
```
times σ^(7/2). This follows from the exact physical a_i^(5/2) prefactors, Jacobians dt_i=a_i^-2 |da_i|, a_i=σu_i and stick-breaking determinant 1−v; the remaining factor in signed Wick contraction depends only on the held total s=κ+σ. No positive proxy replaces that signed factor. The overall frozen a4 factor and orientation sign are irrelevant nonzero constants. Absolute convergence and locally uniform physical continuation follow from the same positive determinant Gram bound on a compact positive b range, now with compact free widths; exact common contours below ensure both original powered monodromies commute with this signed three-width integral.

## Secondary relative differential and its residual punctures

Set k=1000+κ=2001/2 and b=c0/(1+c0 s), so σ=1/b−k and the b interval is [5/5007,5/5003]. The signed 12-mark numerator is derived from the physical old effective block A_b, ν=15/2, exactly as for full four-path integration. In the pair-normalized covariance numerator each mixed entry is b times the old fixed adjugate vector, and distinct new-new entry is −b det A0. This additionally makes the numerator, and its recovered R(w,b), vanish to order at least two in b at b=0 for generic w: each matching among the four new marks needs at least two b factors, and L1,g are generically units there.

After the original two physical w monodromies and differentiation, the secondary relative form, up to a fixed nonzero constant, is
```
eta = [ (1−k b)^4 / b^4 ] R(w,b) db / Y,
Y²=Q=(1−k b) q(w,b).
```
Here σ^(7/2) times the determinant/Jacobian half-power b^-1/2 gives exactly that ratio and quartic, unlike the even-free-width case. This new relative quartic is nonisotrivial; at finite regular w its four branch points are the three rational Möbius roots of q and the fixed root b=1/k. The two contour endpoints 5/5007 and 5/5003 are *not* that fixed branch. R has denominator L1^11g^16, is O(1) at b infinity, and its b² numerator vanishing shows that eta has poles of order at most two at the two nonsingular points above b=0. These points are its only possible residues: branch poles are second kind by oddness, and the quartic infinities regular. Write their residues ±r(w), with r algebraic on the finite cover choosing sqrt(Q(0,w)). We do not discard this third-kind contribution.

## Exact normalized first-w jet and nonexact compact part

In b, use the relative basis dw-free notation e0=db/Y, e1=(b²+Q3 b/(2 Q4))db/Y and e_res=db/(bY), with Q_j the relative quartic coefficients. The first two are the second-kind de Rham basis and the last has exactly the two stated residue channels. To reduce eta and its Gauss–Manin derivative D_w eta at w=1, use an odd exact primitive S Y with S denominator b L1^11 g^16 at order zero, and b L1^12 g^17 for the first jet. The simple b pole suffices to kill the double pole, leaving the explicit e_res coordinate; w differentiation does not move b=0 and raises each other possible branch divisor power by at most one. No polynomial part of S is required because the original and differentiated coefficients are bounded at infinity and the two possible finite remnants have degree at most two. The two systems have ranks 47 and 50. More than the required cleared degree+1 distinct regular b samples are checked, with exact good modular pivots and consistency. The first w-jet is calculated in a truncated modular ring from exact rank-one affine adjugate cubes with one fixed ν=15/2; it is not a finite difference.

In the listed basis, exact modular triples and correction are:
```
p=1000003:
 eta = (176714,54517,568584)
 D_w eta = (694002,937588,391382)
 D_w eta − (r′/r) eta : (137350,669386,0)
 j_w′=271
p=1000033:
 eta = (677577,569131,751856)
 D_w eta = (483441,375970,98965)
 D_w eta − (r′/r) eta : (234043,523584,0)
 j_w′=299138 .
```
The ratio r′/r at the anchored fiber is C_D/C, where C and C_D are the residue-basis coefficients of eta and D_w eta in the same anchored gauge. Indeed their respective residues are C/Y(0) and C_D/Y(0), and the derivative of a residue is the residue of the actual first parameter derivative because the puncture coordinate b=0 is fixed. One must not differentiate C alone while ignoring the varying Y(0). The nonzero unit pivots, C and normalized derivatives at both primes certify exact characteristic-zero nonzero second-kind class. The actual normalization D_w(eta/r) differs from the displayed residue-free combination only by the common nonzero algebraic scale 1/r. It is therefore second kind and nonexact. Nonconstant j and irreducible SL2 relative cycle monodromy give a non-Liouvillian period of this normalized derivative against any nonzero compact cycle (also on the finite cover fixing r).

## Secondary endpoint transport with punctures

The exact named common-contour replay below checks both original w monodromies across the entire prescribed b interval, including fixed upper approach/detour, isolated endpoint logs and all six secondary endpoint events in smooth relative quartic fibers. Thus it is the same signed original graph after the actual three-dimensional integration whose differentiated double variation is now the relative eta integral. Use two **single** secondary loops at different moving root labels meeting the same b endpoint, preserving the other endpoint. On the quartic punctured by the b=0 poles, each difference is a relative chain from the chosen lift of the first endpoint to its opposite lift through the named ramification point. Their difference has nonzero compact homology modulo 2, by the same holomorphic Abel two-torsion argument as in the second-kind relative proof. Changing conjugating transport changes its compact class only by a doubled absolute cycle; puncture circles must now be retained rather than silently ignored.

Let P(w) denote the resulting sum/difference of eta periods on this transported chain. Subtracting an exact relative primitive only changes the algebraic endpoint values, which cancel on subtracting the two same-endpoint variations. Any puncture loops in the chain contribute integer multiples of 2πi r(w) because there are just the two opposite residues. Thus P(w)/r(w) has puncture ambiguities only by constants. Differentiating gives a period of D_w(eta/r) along the nonzero compact cycle and kills those constants exactly. This derivative is non-Liouvillian by the exact nonzero second-kind class and irreducible moving quartic. If the actual original integrated moving w primitive were ordinary algebraic-dlog, its successive monodromies, derivative, algebraic residue division and final derivative would be Liouvillian, contradiction. Neither a third-kind residue nor a formal branch half-power alone is used as evidence of elliptic necessity.

## Replay A: exact compact-domain common primary contours and secondary endpoints

Run the [standalone checker](verify_n12_three_compact_width_contours.py).

## Replay B: signed modular anchored relative jets (both primes)

Run the [standalone checker](verify_n12_three_compact_width_normalized_jet.py).

Run the checkers with Python, SymPy and the repository `code/` directory on PYTHONPATH. Pass 1000003 or 1000033 as the prime argument to the normalized-jet checker.
