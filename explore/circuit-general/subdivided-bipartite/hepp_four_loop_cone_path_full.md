# Exact completed four-loop cone-over-path kernel at all holomorphic sources

In the inherited order [path edges 01,12,23,34; spoke edges 05,15,25,35,45], with gauge t_01=1, zero real momenta/displacement and no extra current word, the ordinary H=T=1 graph is exactly

    K = (π² λ₀ λ₄ / 180)
        * [(λ₀+2λ₁+2λ₂)(λ₄+2λ₃+2λ₂) + 8λ₂²].

The independent peripheral sources are λ₀,…,λ₄; the source at cone vertex 5 is their negative sum. In particular the pinned elliptic slice of hepp_cone4_actual_interval.md has (λ₀,…,λ₄)=(-159/35,-213/70,43/70,-143/210,1607/210), giving the completely integrated value (42355793813/3241350000)π². This is a non-book example of a nonzero global value in a simple even-zeta class despite the genuine non-elementary original fixed-current q differential and its completed first physical subintegration.

## Exact finite derivation

The completed result is homogeneous degree four in the source variables, because the holomorphic current volume is degree four and all Schwinger coefficients are independent of λ. At each degree-two peripheral end 0,4, use total and split-fraction Schwinger coordinates on its two incident links. The two cycle columns are equal up to sign, so M and its real differential depend on their total only. At zero local source the current on that two-link path is independent of the split fraction; the holomorphic volume has no split derivative and the raw density vanishes. Thus λ₀λ₄ divides the result. Reversing peripheral path labels preserves the graph and has even edge permutation (even reversals on the four path links and on the five spoke links), so the residual quadratic is reflection invariant. In u=λ₀+λ₄, v=λ₁+λ₃, w=λ₂, p=λ₀−λ₄, q=λ₁−λ₃ it has exactly nine possible coefficients, on u²,v²,w²,uv,uw,vw,p²,pq,q².

The replay evaluates nine integer-source configurations of nonzero λ₀λ₄ with independent rows in this nine-dimensional space. For each it constructs the full exact raw numerator from Cauchy–Binet Wick covariances and source-weighted spanning-tree currents, collects identical Schwinger monomials before integrating, and evaluates the surviving terms by a fixed eight-step series/parallel Beta recipe. Every used Beta exponent is positive; the smallest doubled Beta argument reported is 1. At the pinned elliptic sample there are 90,730 combined nonzero monomials. A distinct grounded-incidence covariance calculation verifies the exact polynomial density independently on positive rational Schwinger values, and two supplementary exact source values (including the earlier elliptic sample) are held out of the interpolation and matched afterward. The nine recovered rational coefficients, after removing π², are [1,4,48,4,8,16,−1,−4,−4]/720; this yields the displayed factorization.

The companion series–parallel theorem explains the absence of odd zetas in this result without requiring any special property of this particular source polynomial. It does not establish the form of arithmetic constants for an irreducible graph.
