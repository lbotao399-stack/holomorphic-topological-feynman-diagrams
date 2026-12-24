# Count monotonicity on a closed physical gauge window

For the fixed exterior even-path family, at every fixed gauge g in [20/21,20/19], the positive source root is unique at each integer r≥1. Its raw value xi_r(g) strictly increases with r, and xi_r(g)/r strictly decreases. No claim about maximal window or about any gauge outside it.

Put y=1/g, t=1/r, w=xi/r, h=w+y. Using the same exact polynomial coefficient model and measured O5 affine primitive as the [unit-gauge certificate](../ht-even-return-unit-gauge-global-drift/README.md), define
  H(t,h,y) = sum_{k=0}^7 c_k(t) sum_j binom(k,j) h^(k-j) y^j mu_j(t).
The central moments mu_j are those proved there. For actual integer r this is precisely E[P_r(w+y X_r)]. For noninteger t it is a formal polynomial only, not an amplitude for a noninteger-loop graph. The exact code holds y in [19/20,21/20]. Its third Bernstein coordinate retains y dependence rather than bounding expanded monomials separately.

On each of sixteen closed rational t-cells covering [0,1/7], test sign at both h-faces of a constant bracket containing h>y, uniformly in y. Neighboring h-brackets overlap. On the whole closed tube verify H_h<0, H_t>0 and (h−y)H_h+t H_t<0 by exact correlated affine Bernstein controls. Separately verify H(t,y,y)>0, i.e. positivity on xi=0, in every cell. Every tensor index is tested, with absent coefficients interpreted as zero. The exact positive face and negative face certify a root; strict negative H_h makes it unique in the tube and makes adjacent brackets identify the same root. This is the actual unique positive root at integer counts by the global phase result and positive axis sign. At fixed y, w_t=h_t=−H_t/H_h>0, and differentiation of the raw source gives ( (h−y)H_h+t H_t )/H_h>0 as r increases. Thus both monotonicities hold for r≥7, including the join.

For r=1,...,7, re-expand h=w+y and isolate roots in uniform rational w brackets, again with strictly positive axis values. Every raw-source bracket (multiply w by r) is strictly to the left of the next one. Every previous normalized source bracket is strictly to the right of the next one except r=6,7, whose boxes overlap. On that entire overlap, the exact correlated difference G_6(w,y)−G_7(w,y)>40003 where G_r=H(1/r,w+y,y). If w_6≤w_7, the order of the separate interval endpoints forces w_7 to lie in the overlap. Evaluating the strictly positive difference at w_7 then gives G_6(w_7,y)>0, impossible since count 6 has exactly one positive root, crosses downward there, and tends to −∞. Hence w_6>w_7 as well. This proves the complete integer sequence and uses no assumed monotonic interpolation below r=7.

Run:
~~~sh
python3 replay.py ../ht-all-even-return-physical-phase/phase_inputs.json windows.json
~~~
The independent compact replay reconstructs the central moment expansion, forms physical count derivatives before the Bernstein transform, checks every closed gauge/count tube, and verifies all early witnesses including the correlated comparison on the only overlapping pair. Only Python's standard library is required. No numerical integration is used by this replay.
