# Native phase cap for pointwise physical angular comparison

The simple global H2 phase cap from the integrated width certificates is empirically too weak for the new pointwise minus projection: its adverse/active ratio reaches about .625 near z=1. Replace it with the following directed 16-step monotone approximation in the already analytically flattened one-dimensional conditional conductance. It has no new adaptive shape dimension.

Use native l, s as in the signed quadrature note, and X=s+(1−s)u. The exact two phase arguments are
  a(s,u)=u[u+(2−u)s]/[(1+s)X²],
  ξ(l,X)=(1−l)/(1−lX²).
Both a and ξ increase in u. For a, this also follows from a=(1−s²/X²)/(1−s²). The phase a decreases in s: from its explicit formula,
  ∂_s log a = 2(1−u){1/[(1+s)(u+(2−u)s)]−1/X}≤0,
because (1+s)(u+(2−u)s)−X=(1+u)s+(2−u)s²≥0. The phase ξ increases in X and decreases in l, directly by differentiation. Consequently, for any native rectangle with certified s∈[s_−,s_+] and l≥l_−, the exact normalized conditional phase average is bounded by
  (1/m)Σ_(i=1)^m [a(s_−,i/m)]^(3/2)·(2/π)Φ(ξ(l_−,s_++(1−s_+)i/m)).
All terms are positive and elementary. At degenerate corner s_−=0 use a(0,u)=1 for u>0; at ξ upper=1 the normalized Φ upper is one. For directed arcsines either use existing directed atan routine through arcsin √ξ=atan √(ξ/(1−ξ)), or the positive Beta/chord schemes. No profile averaging or signed rounding is used in this inequality.

Experimental comparison (using exact active density and pointwise native phase cap at each fine quadrature shape, not yet Cartesian intervals) with m=16 gave largest observed adverse active ratios .381 (minus) and .239 (plus), versus .625 and .329 under the earlier coarse H2 cap. This isolation matters: the conditional conductance dependence, not a more refined old width mesh, is the primary obstacle. Together with the staged positive active polynomial minorant, this is a route to a rigorous three-axis (z, real native shape) certificate if end strips are separated and tested. It is not yet a sign result on any new width.
