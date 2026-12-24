# Joint midpoint and axial-contrast score bound

Keep the same hyperboloid midpoint definitions and the original signed marked score in GEODESIC_MIDPOINT_CONTRACTION.md. Define A_+=atanh(tanh(h) ell_+(v)/ell_+(m)) and A_-=atanh(tanh(h) ell_-(v)/ell_-(m)). Both belong to [-h,h]. Directly taking logarithms of the two endpoint linear forms gives Y=A_+-A_- and

    (s_y+s_z)/2-s_m = (log cosh(A_-)-log cosh(A_+))/2.

For z=|Y| in [0,2h], the maximum difference between log cosh values at arguments z apart in [-h,h] is log cosh h-log cosh(h-z). Indeed log cosh is convex and even, so its directed increment of fixed length is increasing as the left endpoint increases. In particular

    |X| <= min{(P+Q)/2,
               R+(log cosh h-log cosh(h-z))/2}
         <= R + lambda z,    lambda=(tanh h)/2.

This bound is uniform over all placements at the true labelled shape. The first inequality can be used directly in a single-variable positive envelope; the second gives a closed quadratic certificate as follows.

Let u=(P+Q)/2, a=(cosh u cosh D)/2 and c=5/8. By the entire positive cosh series, cosh X-1<=(X^2/2)cosh u and cosh(3Y/2)-cosh Y >= c z^2. Therefore

    A-E <= a(R+lambda z)^2 - c z^2.

If a lambda^2 < c, complete the square and maximize over all real z to get

    A-E <= [a c/(c-a lambda^2)] R^2.

This uses the actual labelled score, not the corresponding score with averaged placement weights. In particular when R=0 and a lambda^2<c, the actual score is nonpositive for every placement, and strictly negative at z>0. The original nonnegative phase, beta, and Haar weights can be retained without modification.

## Explicit open three-dimensional region

For 0.39<P,Q<0.41 and 0.69<D<0.71 every triple is a strict triangle, since P+Q>0.78 and |P-Q|<0.02. In fact the non-strict rectangle endpoints obey the directed bounds

    R < 0.22,    a < 0.69,    lambda < 0.18.

The first follows from cosh R<=(cosh 0.41)/(cosh 0.345)<cosh 0.22. The second follows from cosh 0.41 cosh 0.71/2<0.69. The third follows from tanh h<=h<=0.355. The uniform new upper is at most

    (0.69)(5/8)(0.22)^2 / ((5/8)-(0.69)(0.18)^2)
     = 41745/1205288 < 0.034635.

The old sharp cubic upper is cosh u-1 because cosh u<9/4; it is at least u^2/2>=0.39^2/2. The ratio of these two certified bounds is less than 0.456, hence the old positive score envelope drops by more than 54.4 percent throughout this quantitative open region. The same sufficient criterion defines larger true-shape regions without making any claims about their integrated masses. No numerical debit is asserted.
