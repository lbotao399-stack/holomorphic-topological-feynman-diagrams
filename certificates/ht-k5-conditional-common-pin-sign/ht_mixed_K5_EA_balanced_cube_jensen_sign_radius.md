# All-mode conditional sign over a substantially wider balanced interval

For the actual balanced axial triple (m−h,m,m+h), the full-height regular contribution at all weighted modes is strictly negative whenever
 149575/100000 ≤ exp h < r_*,   2≤ exp m≤201/100,
where r_* is the sharp pointwise threshold root of r⁵−r⁴−r−1=0. The explicit below-threshold width is now approximately .001344 in exp h (rather than .000014 from the former uniform-cube lower). This is a conditional balanced result, not an integrated sign over all axial triples.

The exact owner, physical normalization and common positive generating weight are unchanged from the previous all-mode proof. In particular n=exp(−L)≤exp(−4h)<1/5; H(n)=n Jtot(n)/J_0(0)=Σ_(k≥0)(k+1)^5 n^(k+1) Cat(k)/4^k. The earlier Catalan geometric sum, slightly sharpened as in the checker, bounds Jtot/J_0(0) by 49/10. Thus the whole positive comparison mass M is less than (72/5)(49/50) J_0(0)=14.112 J_0(0), using the same three pin-mass upper factors 4,9/4,8/5. The minimum exp h here is above 7/5, so those elementary pin upper bounds and the prior compact middle-kernel gain >4/15 remain valid.

## Exact cube mass with true phase Jensen

Use the same cube Q, all three b_i=tanh t_i in [−1/2,1/2], but now integrate its ACTUAL independent truncated pin laws proportional to 1/(C_i−b_i), C_i=cosh s_i, rather than taking the worst-case pin density and worst-case perimeter at every point. The normalization (cube mass before n·Jtot) is the product of log[(C_i+1/2)/(C_i−1/2)]. Since the three C_i are bounded above by 53/50,63/50,17/10 respectively on the stated range, the positive log series gives a lower product
 Π_C [1/C + 1/(12 C³)]
with those three rational C bounds. This is >.512.

In each normalized truncated pin law E[b²]≤1/10. Indeed symmetry of ±b reduces to the even geometric series with z=1/(4C²)≤1/4:
 E[b²]=(1/4) [Σ_(l≥0) z^l/(2l+3)]/[Σ_(l≥0) z^l/(2l+1)]
       ≤(1/4)[1/3+z/(5(1−z))]≤1/10.
By convexity of (1−u)^(-1/2) for u=b², its secant on [0,1/4] gives c^(-1)≤1+(5/8)b² (verify 2/sqrt(3)<37/32), so E[1/c]≤17/16. Also E[b/c]≥0 by pairing b and −b in the exact pin weight. Independence on Q and the true Fermi formula then give for each edge of axial gap d
 E_Q[cosh D] = cosh(d) E[1/c_i]E[1/c_j]−E[b_i/c_i]E[b_j/c_j]
              ≤cosh(d)(17/16)².
As arcosh is concave, the two short edges (d=h) have mean distance <log2 and the long one (d=2h) has mean distance <log(27/10). These follow from exact rational cosh comparisons at exp h≤3/2. Hence E_Q[L]<2log2+log(27/10). Convexity of exp(−L) yields E_Q[n]>5/54.

The positive polynomial of the first five terms of H is increasing and convex on n≥0. Jensen, followed by the cube pin normalization lower above, yields
 M_Q/J_0(0) >
 [Π_C (1/C+1/(12C³))] · Σ_(k=0)^4 (k+1)^5 (5/54)^(k+1) Cat(k)/4^k > .09853.
This compares with the old uniform-cube bound only >1/750. The phase improvement is achieved by TWO legitimate Jensen steps on the same product-restricted physical pin law; none assumes that shape distances between edges are independent.

## Final same-owner comparison

Write T(r)=r−1/r+(r²−r)/(r³+1) as before. The positive compact middle-kernel surplus is > (4/15) M_Q/M > .00186 relative to P·M. It exceeds the normalized worst pointwise debt L0(1/T−1), which by monotonicity in the chosen interval is at most (5/6)(1/T(1.49575)−1)<.001843. Thus the actual all-mode E−A conditioned height integral is positive, and the regular sign is strictly negative, despite positive pointwise configurations below r_*. Every numerical inequality here is an elementary rational comparison in the standalone verifier. No quadrature, numerical endpoint for the full period, or publication is used.
