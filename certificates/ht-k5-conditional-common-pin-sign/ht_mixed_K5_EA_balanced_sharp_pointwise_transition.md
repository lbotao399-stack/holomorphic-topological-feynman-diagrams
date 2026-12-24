# Balanced axial family: exact sharp pointwise barrier

Restrict only to equal axial gaps a=b=s>0, allowing arbitrary transverse heights and arbitrary common axial shift. The exact physical permutation-averaged regular score is strictly negative at every finite height tuple if and only if e^s is at least the unique r_*>1 with
 r_*^5−r_*^4−r_*−1=0.
This sharpens the all-height sufficient condition s≥log(7/4) to s≥log r_*<log(3/2). At and above this barrier the whole-height conditional regular sign is negative. Below the barrier there are positive regular pointwise configurations; below-barrier whole-height sign is not determined here, and in particular the previous tiny comparable common-pin conditional negative result remains compatible.

## Uniform physical kernel ratio is exact and sharp

Keep the actual beta kernel and write the normalized edge coefficient as K_k(d)=sqrt(c_i c_j) exp(D/2)J_k(exp(−2D)). The common factor sqrt(c_1c_2c_3) relating K to B cancels in all three ratios. In the beta integrand the squared elementary factor is
 K_w(d)^2=(1−w²) A+(1+w²) G,
 A=cosh d−b_i b_j,
 G=sqrt{A²−(1−b_i²)(1−b_j²)}.
We have G≤A≤cosh d+1, and
 G²=(b_i−b_j)²+2(cosh d−1)(1−b_i b_j)+(cosh d−1)²,
so G≥cosh d−1. Since A≥G and 0≤w≤1, this proves
 sqrt[2(cosh d−1)] ≤ K_w(d) ≤ sqrt[2(cosh d+1)].
For d>0 the appropriate bounds are strict at every finite pair of heights. Integrate with the SAME positive w^(2k)sqrt(1−w²) weight for each edge; do not separate two differently estimated beta factors. In the balanced shape, the axially middle mark M has opposite axial gap 2s, and both extreme marks L,R have gap s. Therefore
 max(B_L,B_R)/B_M < sqrt[(cosh s+1)/(cosh(2s)−1)] = 1/[2sinh(s/2)].
The limit is sharp for BOTH extreme ratios simultaneously as t_M→−∞ while t_L=t_R→+∞. Indeed b_M→−1 and b_L,b_R→1 make A=G on all edges, attaining the upper cross factors and lower opposite-extremes factor independently of w. Dominated convergence on the bounded beta integrand gives the claimed limiting physical ratios. This is an explicit complementary transverse-height limit, not an integrated height distribution.

## One-dimensional threshold and strictness

The exact balanced scores are U_M>0 and U_L=U_R<0. Write P=U_M, N=−U_L−U_R. As derived previously,
 P/N=2cosh(s/2)+1/[2cosh(3s/2)].
The pointwise E−A score is B_M P−(B_L+B_R)N/2. Thus it is strictly positive for every finite height tuple if P/N≥1/[2sinh(s/2)]. Conversely if this inequality fails, the simultaneous limiting ratios just exhibited give a strictly negative E−A score for sufficiently large finite heights, hence a positive regular score on an open set of heights. This proves the pointwise all-height barrier sharply, including strict finite-height sign at equality.

The preceding inequality is exactly
 2sinh s + sinh(s/2)/cosh(3s/2) ≥1.
With r=e^s>1, the left side is r−r^(-1)+(r²−r)/(r³+1). Multiplying the difference from one by r(r³+1)>0 yields r^5−r^4−r−1. This polynomial has one sign variation and goes from −2 at r=1 to +∞; its positive root is unique. The attached exact arithmetic check brackets r_* between 1497/1000 and 749/500 (in particular <3/2). The simpler test at r=3/2 yields left side 211/210>1.

For s≥log r_*, integrating the pointwise negative regular score over the true full conditional heights preserves strict negativity (choose any axial shift avoiding zero pins for these normalized pin laws). For 0<s<log r_* the sign of the RESULTING whole-height conditional integral has not been classified by this result, even though the pointwise obstruction is sharp. Positive pointwise configurations are not evidence for positive conditional integral. No global K5 endpoint, quadrature, or publication action follows.
