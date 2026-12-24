# Reciprocal regularity of the fixed protected logarithmic coefficient at infinity

Let v be the inverse raw held width used to define the high-width logarithmic germ B(v), and let w=1/v. Separate the normalized compact determinant polynomials a(v,y),d(v,y) from the compact raw polynomials a_raw(w,y),d_raw(w,y). Their exact definitions give a(v,y)=v a_raw(w,y), d(v,y)=v d_raw(w,y). For the signed numerator, N(v,y)=v^6 U_raw(w,y), with U_raw the compact polynomial built from the verified reduced signed layers. Therefore, for positive v and on the previously continued radial pole,
B(v)=v^(-5/2) J(w),
where J(w) is the angular average of the radial residue of
−720·10^28 r^5 U_raw(w,r s) a_raw(w,r s)^(-3/2) d_raw(w,r s)^(-7) dr,
with simplex weight ∏√s_j. The identity uses the positive real branch of v and the inherited a branch. It is an identity of the residue differential, not of the original full integral.

The exact five-coordinate Gram reduction and positive constant c0 from the preceding Perron proof apply directly at w=0. Write K+w11ᵀ as blocks D(w), k(w), h(w); at w=0 all entries remain strictly positive. For each simplex angle, the pole is r=−q, where q=1/λ of P=√S D(w)√S, S=diag(s). At w=0 the support Perron eigenvalue is positive and simple and the support-zero rows add only zero eigenvalues. Uniformity over the angular simplex follows from compactness and continuity of ordered symmetric eigenvalues. At the root,
a_raw(w,−q s)=c0 q (√S k)^T adj(I−qP)(√S k)>0,
by the positive Perron vector and three positive nonzero factors in the adjugate. The determinant zero is simple. Both positivity and simplicity are uniform in angle at w=0.

Consequently one can use angular-continuous local contours over a common neighbourhood of w=0, on which the radial residue is holomorphic in w with bounded integrand; the angular weight is fixed and integrable. Thus J is holomorphic near w=0, with no fractional powers or logarithms there. For positive w it equals the same radial residue selected by the all-positive-real continuation of B; local uniqueness of the Perron radial pole ensures the branch matches. In particular
B(v)=v^(-5/2)[J(0)+O(1/v)] as v→+∞,
and v^(5/2)B(v) has a convergent Taylor series in 1/v there. The existence of the finite coefficient J(0) and O(v^(-5/2)) bound are certified; its sign and nonvanishing are not asserted. If J(0) cancels, the true decay is faster by an integer power. This is only B, not the full normalized physical amplitude nor any complex disk around a v-axis point.

## Mixed signs of the endpoint angular residue

Before multiplying by the simplex square-root angular weight, the physical radial residue of J(0) has exact signs \((- ,+,+,+)\) at the four simplex vertices. The exact sign check expands the local pole to degree six with the determinant power \(a^{-3/2}\) on its positive real branch. Although the angular weight vanishes at the vertices themselves, continuity gives positive-measure interior regions with each sign. Neither the integral nor its vanishing is decided by this test.

The reciprocal regularity follows from [the positive Gram proof](PERRON_CONTINUATION_ENTIRE_POSITIVE_AXIS.md). Independently replay the mixed signs with `python check-reciprocal-vertex-residue-signs.py AFFINE MANIFEST < STREAM`; the protected numerator inputs are not distributed.
