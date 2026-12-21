# Correct physical source has no finite triple zero for b≥4

For every **b≥4 and every physical 0<t<1**, the separated four-terminal middle source has no real finite zero of multiplicity at least three. This lowers the corrected unbounded cutoff b≥10 to b≥4. Simple double folds, including the distant known fold, are not excluded.

## Independent physical tilt check and Bernstein certificate

Start from the raw finite rectangular coefficient, with x=1−r, tau=t/b. After division by sqrt(L(0)) its source integrand has a single common square root sqrt(1−qx), where q=(1+1/b)t/(1+t); the jth raw coefficient is (1−t)V_j(1−x,t/b)[2/(1+b)]^j. It multiplies exp(xi*x*w) (xi*w)^j, integrated over the arcsine x and uniform w. To use the common inverse power (1−qx)^(-3/2), multiply each **raw** coefficient by (1−qx)^2. The checker verifies this direct symbolic polynomial identity independently against the route which first absorbs differing powers p_j=(2,2,1,0) into the four rational weights and then restores (1−qx)^(2−p_j). It cannot conflate the already shifted coefficients with the raw weights.

Set z=1/b and k=t/(1+t); the additional phase-independent factor is 96(1−z)z²(1−k)^3. All four numerators are polynomial after this scaling. Their summed pointwise magnitudes are bounded by the exact rational numerator l1 bound 15000. Now test D=F_xi−F at xi=−3/2, where F denotes the positive normalization. For phase Taylor index n and weight index j, the uniform w integral and differentiation give the coefficient
[(n+j)xi^(n+j−1)−xi^(n+j)]/[n!(n+j+1)].
The tilted expansion coefficient at index m is (2m+1)binomial(2m,m)/4^m, and the arcsine integral of the accumulated x power is again the corresponding central binomial coefficient divided by its power of 4. With degree 76 in the tilt, phase degree 32 and q≤5/8, explicit finite-series tail estimates in the replay are below 10^(-6). The high-degree integer Bernstein conversion proves every coefficient of the signed truncated expression strictly exceeds that error over the one continuous closed algebraic box z∈[0,1/4], k∈[0,1/2]. The printed minimum .00137145 is illustrative, not used as a proof bound. The endpoints z=0 and pinned t=0,1 only bound the actual finite parameters.

Thus G'(-3/2)>0 for G=e^(-xi)F. Decreasing density is already known in this ratio range. If C≤0, it makes G'' strictly negative. If C>0, the single positive-to-negative density change gives at most one curvature zero, and the differentiated finite tails have G' negative at both ends. The verified positive test forces exactly two distinct simple stationary points, excluding any multiple stationary point and, therefore, any triple source zero. No connection claim for saddle graphs outside this region follows.


[Independent exact raw-kernel replay](hepp_ht_mixed_four_terminal_corrected_triple_free_large_ratio_4_replay.py).
